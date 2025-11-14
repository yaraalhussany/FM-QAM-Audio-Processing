Fs = 186000; %according to nyquist theory fs>= 2*fc
fp=19000;
fc=9340;
ac=1;

% for inputting L and R as audio signals
[L, Fs] = audioread('C:\Users\20114\L.wav');
[R, Fs] = audioread('C:\Users\20114\R.wav');


% for making sure  both channels have same length
min_len = min(length(L), length(R));
L = L(1:min_len);
R = R(1:min_len);

t= (0:length(L)-1)/Fs ;
carrier=cos(2*pi*fp*t);
freq_multiplier = 2*fp ;
doubled_carrier = cos(2*pi*freq_multiplier*t);

% for getting baseband signal xb(t)
sum = L + R;
difference = L - R;
difference_modulation = difference .* doubled_carrier;
xb = sum + difference_modulation + carrier;

txb = (0:length(xb)-1)'/Fs;


%FM modulation
  % integration of message
  N = length(xb);
  dt= 1/Fs;
  integral = zeros(N,1);
  for i=2:N
      integral(i)=integral(i-1)+xb(i-1)*dt;
  end

  kf =  2*pi*750; % check
  fm_xb= ac*cos(2*pi*fc*txb + kf .* integral); %xc

%frequency domain analysis
N = length(xb);
f = (-Fs/2:Fs/N:Fs/2-Fs/N);

L_freq = fftshift(fft(L));
R_freq = fftshift(fft(R));

doubled_carrier_freq = fftshift(fft(doubled_carrier));

sum_freq = fftshift(fft(sum));
difference_freq = fftshift(fft(difference));

difference_modulation_freq = fftshift(fft(difference_modulation));
xb_freq = fftshift(fft(xb));

fm_xb_freq = fftshift(fft(fm_xb));


% plotting in time domain
figure (1);
subplot(411)
plot(t, L)
title ('L signal'),xlabel('t'),ylabel('amplitude');

subplot(412);
plot(t, R);
title ('R signal'),xlabel('t'),ylabel('amplitude');

subplot(413)
plot(t, sum)
title ('sum of 2 signals (A) '),xlabel('t'),ylabel('amplitude');

subplot(414)
plot(t,difference )
title ('difference between two signals'),xlabel('t'),ylabel('amplitude');

figure (2);

subplot(311)
plot(t,difference_modulation )
title ('multiplication of - two signals (B)'),xlabel('t'),ylabel('amplitude');

subplot(312)
plot(txb,xb)
title (' baseband signal (xb(t)) (D)'),xlabel('t'),ylabel('amplitude');

subplot(313)
plot(t(1:500), fm_xb(1:500))
title ('FM of xb(t) (E)'),xlabel('t'),ylabel('amplitude');


figure(3);
subplot(211)
plot( t(1:500), carrier(1:500))
title (' carrier (pilot tone generator)'),xlabel('t'),ylabel('amplitude');

subplot(212)
plot ( t(1:500), doubled_carrier(1:500))
title ('carrier after frequency multiplier '), xlabel('t'),ylabel('amplitude');

% plotting in freq domain
figure (4);
subplot(411)
plot(f, L_freq)
title ('L signal'),xlabel('f'),ylabel('amplitude');

subplot(412);
plot(f, R_freq);
title ('R signal'),xlabel('f'),ylabel('amplitude');

subplot(413)
plot(f, sum_freq)
title ('sum of 2 signals (A)'),xlabel('f'),ylabel('amplitude');

subplot(414)
plot(f,difference_freq)
title ('difference between two signals (B)'),xlabel('f'),ylabel('amplitude');

figure (5);

subplot(311)
plot(f,difference_modulation_freq )
title ('multiplication of - of two signals (B)'),xlabel('f'),ylabel('amplitude');

subplot(312)
plot(f,xb_freq)
title (' baseband signal (xb(t)) (D)'),xlabel('f'),ylabel('amplitude');

subplot(313)
plot(f,fm_xb_freq)
title (' FM of xb(t) (E)'),xlabel('f'),ylabel('amplitude');