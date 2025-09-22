clc;
clear;
close all;

%% 1. Source Signal Generation
A = 10; % Amplitude
fc = 180; % Carrier frequency
fs = 50 * fc; % Sampling frequency
sig_interval = 0.05; % Signal interval
t = 0:1/fs:sig_interval;
n = length(t);

% Input signal: Combination of sine and cosine
x = A * (sin(2*pi*(fc/3)*t) + sin(2*pi*fc*t) + cos(2*pi*(fc/2)*t));

%% 2. Source Coding - Delta Modulation (Encoding)
dlt = 0.1 * max(abs(x)); % Step size
xq = zeros(1, n); % Quantized signal
bit_stream = zeros(1, n); % Delta modulated bits
xq(1) = x(1); % Initial quantized value

for i = 2:n
    if x(i) >= xq(i-1)
        bit_stream(i) = 1;
        xq(i) = xq(i-1) + dlt; % Increase step
    else
        bit_stream(i) = 0;
        xq(i) = xq(i-1) - dlt; % Decrease step
    end
end

%% 3. Channel Coding - Reed-Solomon Encoding
% Convert bit stream to symbols (4 bits per symbol for GF(2^4))
pad_len = mod(4 - mod(length(bit_stream), 4), 4); % Ensure multiple of 4
bit_stream_padded = [bit_stream, zeros(1, pad_len)];
if mod(length(bit_stream_padded), 4) ~= 0
    error('Bit stream length is not a multiple of 4, reshape will fail.');
end
symbols = bi2de(reshape(bit_stream_padded, 4, []).', 'left-msb'); % Convert bitstream to symbols

% RS Encoder Configuration (over GF(2^4))
n_rs = 15; % Codeword length
k_rs = 7;  % Message length (stronger error correction)
rsEncoder = comm.RSEncoder('CodewordLength', n_rs, 'MessageLength', k_rs, 'BitInput', false);

% Ensure multiple of k_rs
pad_rs = mod(k_rs - mod(length(symbols), k_rs), k_rs);
if pad_rs > 0
    symbols_padded = [symbols; zeros(pad_rs, 1)];
else
    symbols_padded = symbols;
end

% RS Encoding
encoded_rs = rsEncoder(symbols_padded);

%% 4. Line Coding - Bipolar NRZ Encoding
bipolar_nrz = zeros(1, length(encoded_rs) * 4);
alternate = 1;

for i = 1:length(encoded_rs)
    bits = de2bi(encoded_rs(i), 4, 'left-msb');
    for j = 1:4
        idx = (i-1)*4 + j;
        if bits(j) == 1
            bipolar_nrz(idx) = alternate * 5;
            alternate = -alternate; % Alternate for next bit
        else
            bipolar_nrz(idx) = 0; % Set to 0 if bit is 0
        end
    end
end

%% 5. Adding AWGN Noise
SNR = 15; % Increased SNR to reduce errors
noisy_signal = awgn(bipolar_nrz, SNR, 'measured');

%% 6. Decoding Process
% Bipolar NRZ Decoding
decoded_bits = zeros(1, length(noisy_signal));
threshold = 3; % Adjusted threshold for better decoding

for i = 1:length(noisy_signal)
    decoded_bits(i) = (noisy_signal(i) > threshold || noisy_signal(i) < -threshold);
end

% Group bits back into symbols for RS decoding
decoded_symbols = bi2de(reshape(decoded_bits, 4, []).', 'left-msb');

%% 7. Reed-Solomon Decoding
rsDecoder = comm.RSDecoder('CodewordLength', n_rs, 'MessageLength', k_rs, 'BitInput', false);

% RS Decoding
num_blocks = floor(length(decoded_symbols) / n_rs); % Number of complete blocks

% Only keep the complete blocks for decoding
decoded_symbols_blocks = decoded_symbols(1:num_blocks * n_rs);
decoded_symbols_blocks = reshape(decoded_symbols_blocks, n_rs, num_blocks); % Reshape for decoding

% RS Decoding
recovered_symbols = zeros(k_rs, num_blocks);
for i = 1:num_blocks
    recovered_symbols(:, i) = rsDecoder(decoded_symbols_blocks(:, i));
end

recovered_symbols = reshape(recovered_symbols, 1, []); % Reshape back to a single row

% Convert symbols back to bit stream
recovered_bitstream = reshape(de2bi(recovered_symbols, 4, 'left-msb').', 1, []);

% Remove padding bits
recovered_bitstream = recovered_bitstream(1:length(bit_stream));

%% 8. Delta Demodulation (Decoding)
xq_demod = zeros(1, n);
xq_demod(1) = xq(1);

for i = 2:n
    if i <= length(recovered_bitstream) && recovered_bitstream(i) == 1
        xq_demod(i) = xq_demod(i-1) + dlt;
    else
        xq_demod(i) = xq_demod(i-1) - dlt;
    end
end

% Low-pass filter to smooth the reconstructed signal
[b, a] = butter(4, fc/(fs/2), 'low');
x_filtered = filter(b, a, xq_demod);

%% 9. Plot Results
figure;
subplot(4,1,1);
plot(t, x, 'k', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('Amplitude'); title('Original Signal'); grid on;

subplot(4,1,2);
stairs(t, bit_stream, 'r', 'LineWidth', 1.2);
xlabel('Time (s)'); ylabel('Bit Value'); title('Delta Modulated Bitstream'); ylim([-0.5, 1.5]); grid on;

subplot(4,1,3);
samples = 1:length(bipolar_nrz); % Define x-axis range
stairs(samples, bipolar_nrz, 'b', 'LineWidth', 1.2);
xlabel('Samples'); ylabel('Amplitude'); title('Bipolar NRZ Encoded Signal');
xlim([1, length(bipolar_nrz)]); % Set x-axis range
grid on;

subplot(4,1,4);
plot(t, x, 'k', 'LineWidth', 1.5); hold on;
plot(t, xq_demod, 'r--', 'LineWidth', 1.2);
plot(t, x_filtered, 'b', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('Amplitude'); title('Reconstructed Signal after Decoding');
legend('Original', 'Reconstructed', 'Filtered'); grid on;

%% 10. Plot Noisy Signal
figure;
plot(t, noisy_signal(1:length(t)), 'm', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('Amplitude'); title('Noisy Message Signal'); grid on;

%% 11. Error Rate Calculation
% Ensure both bitstreams have the same length for comparison
min_len = min(length(bit_stream), length(recovered_bitstream));
bit_errors = sum(bit_stream(1:min_len) ~= recovered_bitstream(1:min_len));
ber = bit_errors / min_len;
disp(['Bit Error Rate (BER): ', num2str(ber)]);

% Check Pre-RS BER (to see errors before RS correction)
pre_rs_bit_errors = sum(decoded_bits(1:length(bit_stream)) ~= bit_stream);
pre_rs_ber = pre_rs_bit_errors / length(bit_stream);
disp(['Pre RS Bit Error Rate: ', num2str(pre_rs_ber)]);