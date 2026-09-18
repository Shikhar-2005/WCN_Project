function xp=add_pilot(x,Nfft,Nps)
% CAZAC (Constant Amplitude Zero AutoCorrelation) sequence --> pilot
% CAZAC(㶨) --> Ƶ
% Nps : Pilot spacing|Ƶ



if nargin<3, 
    Nps=4; 
end
Np=Nfft/Nps; % Number of pilots|Ƶ
xp=x; % an OFDM signal including pilot signal|׼ƵźڵOFDMź
for k=1:Np
   xp((k-1)*Nps+1)= exp(j*pi*(k-1)^2/Np);  % Pilot boosting with an even Np|ʽ7.17185ҳ
   %xp((k-1)*Nps+1)= exp(j*pi*(k-1)*k/Np);  % Pilot boosting with an odd Np
end
% CAZAC (Constant Amplitude Zero AutoCorrelation) sequence --> pilot