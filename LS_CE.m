function H_LS = LS_CE(Y,Xp,pilot_loc,Nfft,Nps,int_opt)
% LS channel estimation function|LSŵ
% Inputs:
%       Y         = Frequency-domain received signal|Ƶź
%       Xp        = Pilot signal|Ƶź
%       pilot_loc = Pilot location|Ƶλ
%       N         = FFT size|FFTС
%       Nps       = Pilot spacing|Ƶ
%       int_opt   = 'linear' or 'spline'|ֵ/ֵ
% output:
%       H_LS      = LS channel etimate|LSŵ



Np=Nfft/Nps; % Ƶ
k=1:Np; 
LS_est(k) = Y(pilot_loc(k))./Xp(k);  % LS channel estimation|LSŵ
if  lower(int_opt(1))=='l', % ȷֵ
    method='linear'; 
else
    method='spline';  
end
H_LS = interpolate(LS_est,pilot_loc,Nfft,method); % Linear/Spline interpolation|/ֵ