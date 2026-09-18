function y_CFO=add_CFO(y,CFO,Nfft)
% To add an arbitrary frequency offset|ʩCFO
% Input: y    = Time-domain received signal|ʱź
%        dCFO = FFO (fractional CFO) + IFO (integral CFO)
%        Nfft = FFT size;|FFTС



nn=0:length(y)-1; 
y_CFO = y.*exp(j*2*pi*CFO*nn/Nfft); % 5.3133ҳ
% plot(real(y_CFO),imag(y_CFO),'.')