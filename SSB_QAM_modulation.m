Fs = 44100; %sampling frequence for audio
fc = 10000; % carrier frequency
ac = 1;

%inputting two audio signals
 disp('Recording voice signal 1...');
 record1 = audiorecorder(Fs, 16, 1);
 recordblocking(record1, 3);
 message1 = getaudiodata(record1);
 message1 = message1';

 disp('Recording voice signal 2...');
 record2 = audiorecorder(Fs, 16, 1);
 recordblocking(record2, 3);
 message2 = getaudiodata(record2);
 message2 = message2';

 t = 0:1/Fs:length(message1)/Fs - 1/Fs;


% making sure they have the same length

    if length(message1) > length(message2)
        message1 = message1(1:length(message2));
    elseif length(message2) > length(message1)
        message2 = message2(1:length(message1));
    end
        T = length(message1)/Fs;
        t = 0 : 1/Fs : T-1/Fs;
        N = length(message1);              % Number of samples
        f = (-N/2:N/2-1)*(Fs/N);

%manual hilbert transform
       function z = my_hilbert(x)
    N = length(x);
    Xf = fft(x);

    h = zeros(size(x)); %frequency domain filter
    if mod(N,2) == 0 %even
        h(1) = 1;
        h(N/2+1) = 1;
        h(2:N/2) = 2;
    else    % odd
        h(1) = 1;
        h(2:(N+1)/2) = 2;
    end

    z = ifft(Xf .* h); %to get analytic signal, which is message + imaginary of hilbert(message)
end


    carrier =  ac* cos(2*pi*fc*t);
    shifted_carrier = ac* sin(2*pi*fc*t);

    hilbert_transform1 = my_hilbert(message1);
    hilbert_transform2 = my_hilbert(message2);
% usb of first message and lsb of second one
    usb = (message1.*carrier )- ( hilbert_transform1 .*shifted_carrier );
    lsb =( message2.*carrier ) + ( hilbert_transform2 .*shifted_carrier );

%first step of recovering the original messages
    recovery_1= 2*usb.*carrier;
    recovery_2= 2*lsb.*carrier;


% frequency domain
%first messages and carriers in f domain
    message1_freq = fftshift(fft(message1));
    message2_freq = fftshift(fft(message2));

    carrier_freq = fftshift(fft(carrier));
    shifted_carrier_freq = fftshift(fft(shifted_carrier));
    %hilbert functions in f domain
    hilbert_transform1_freq = fftshift(fft(hilbert_transform1));
    hilbert_transform2_freq = fftshift(fft(hilbert_transform2));
    %ssb's in f domain
    usb_freq = fftshift(fft(usb));
    lsb_freq = fftshift(fft(lsb));
    %first part of recoveries in f domain
    recovery_1freq = fftshift(fft(recovery_1));
    recovery_2freq = fftshift(fft(recovery_2));

    f_cutoff = 4000; %standard cutoff frequency, required for LPF

    %last step filtering the recovery parts
    filtered_message1 = lowpass(recovery_1,f_cutoff,Fs);
    filtered_message2 = lowpass(recovery_2,f_cutoff,Fs);

    filtered_message1_freq = fftshift(fft(filtered_message1));
    filtered_message2_freq = fftshift(fft(filtered_message2));


    %QAM modulation------------------------------------

    carrier_I = cos(2*pi*fc*t);
    carrier_Q = sin(2*pi*fc*t);

    I_channel = message1 .* carrier_I;        %in phase channel
    Q_channel = message2 .* carrier_Q;        %quadrature channel

    qam_transmitted = I_channel + Q_channel;

%demodulation
    demod_I = qam_transmitted .* carrier_I;
    demod_Q = qam_transmitted .* carrier_Q;

    demod_I_freq = fftshift(fft(demod_I));
    demod_Q_freq = fftshift(fft(demod_Q));

    [b, a] = butter(6, f_cutoff/(Fs/2));
    demod_m1 = filtfilt(b, a, demod_I) * 2;
    demod_m2 = filtfilt(b, a, demod_Q) * 2;

   % phase_error_deg = 10;
   %phase_error_rad = phase_error_deg * pi/180;
   %freq_error = 100;

%frequency domain
N = length(qam_transmitted);
f = (-Fs/2:Fs/N:Fs/2-Fs/N);

qam_transmitted_freq = fftshift(fft(qam_transmitted));
demod_m1_freq = fftshift(fft(demod_m1));
demod_m2_freq = fftshift(fft(demod_m2));

    %plotting in f domain
  figure(1);
  subplot(411);
  plot(t, message1);
  title('Message Signal 1 In T');
  xlabel('Time');
  ylabel('Amplitude');

  subplot(412);
  plot(f, message1_freq);
  title('Message Signal 1 In F');
  xlabel('freq(f)');
  ylabel('Amplitude');

  subplot(413);
  plot(t, message2);
  title('Message Signal 2 In T');
  xlabel('T');
  ylabel('Amplitude');

  subplot(414);
  plot(f, message2_freq);
  title('Message Signal 2 In F');
  xlabel('freq(f)');
  ylabel('Amplitude');

  figure(2);

    subplot(211);
  plot(f, hilbert_transform1_freq);
  title('Message Signal 1 Hilbert');
  xlabel('f');
  ylabel('Amplitude');

subplot(212);
  plot(f, hilbert_transform2_freq);
  title('Message Signal 2 Hilbert');
  xlabel('f');
  ylabel('Amplitude');

  figure (3);

  subplot(411);
  plot(f, usb_freq);
  title('USB Of Message 1');
  xlabel('freq(f)');
  ylabel('Amplitude');

    subplot(412);
  plot(f, lsb_freq);
  title('LSB Of Message 2');
  xlabel('freq(f)');
  ylabel('Amplitude');

  subplot(413);
  plot(f, recovery_1freq);
  title('Recovery 1 before filter');
  xlabel('freq(f)');
  ylabel('Amplitude');

  subplot(414);
  plot(f, recovery_2freq);
  title('recovery 2 before filter');
  xlabel('freq(f)');
  ylabel('Amplitude');

  figure(4);

  subplot(411);
  plot(f, (filtered_message1_freq));
  title('Message 1 after filter (f)');
  xlabel('freq(f)');
  ylabel('Amplitude');

  subplot(412);
  plot(f,(filtered_message2_freq));
  title('Message 2 after filter (f)');
  xlabel('freq(f)');
  ylabel('Amplitude');

   subplot(413);
  plot(t, (filtered_message1));
  title('Message 1 after filter (t)');
  xlabel('freq(f)');
  ylabel('Amplitude');

  subplot(414);
  plot(t,(filtered_message2));
  title('Message 2 after filter (t)');
  xlabel('freq(f)');
  ylabel('Amplitude');



  figure(5);

 subplot(211);
  plot(t, I_channel);
  title('Message Signal 1 Channel I (t)');
  xlabel('Time');
  ylabel('Amplitude');

  subplot(212);
  plot(t, Q_channel);
  title('Message Signal 2 In Channel Q (t)');
  xlabel('t');
  ylabel('Amplitude');

 figure (6);

 subplot(211);
  plot(f, demod_I_freq);
  title('Channel I Recovery (with sidebands) ');
  xlabel('f');
  ylabel('Amplitude');

  subplot(212);
  plot(f, demod_Q_freq);
  title('Channel Q Recovery (with side bands)');
  xlabel('f');
  ylabel('Amplitude');

  figure (7);

 subplot(411);
  plot(f, demod_m1_freq);
  title('Channel I Recovery (f)');
  xlabel('f');
  ylabel('Amplitude');

  subplot(412);
  plot(f, demod_m2_freq);
  title('Channel Q Recovery (f)');
  xlabel('f');
  ylabel('Amplitude');

 subplot(413);
  plot(t, demod_m1);
  title('Channel I Recovery (t)');
  xlabel('t');
  ylabel('Amplitude');

  subplot(414);
  plot(t, demod_m2);
  title('Channel Q Recovery (t)');
  xlabel('t');
  ylabel('Amplitude');
