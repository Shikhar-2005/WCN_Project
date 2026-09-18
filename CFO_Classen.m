function CFO_est=CFO_Classen(yp,Nfft,Ng,Nps)
% Frequency-domain CFO estimation using Classen method based on pilot tones
% ClassenڵƵƵCFOƼ
% Nps : Pilot spacing|Ƶ߾ǵƵȡڵʱĲ




if length(Nps)==1, % ʱĿǵƵҲǵƵҪж
    Xp=add_pilot(zeros(1,Nfft),Nfft,Nps); % Pilot signal|Ƶź
else
    Xp=Nps; % If Nps is given as an array, it must be a pilot sequence Xp
end
Nofdm=Nfft+Ng; kk=find(Xp~=0); Xp=Xp(kk); % Extract pilot tones|ȡƵ
for i=1:2 
   yp_without_CP = remove_CP(yp(1+Nofdm*(i-1):Nofdm*i),Ng);
   Yp(i,:) = fft(yp_without_CP,Nfft);
end
%temp= Y(1,kk)*Xp(kk)';
CFO_est = angle(Yp(2,kk).*Xp*(Yp(1,kk).*Xp)')/(2*pi)*Nfft/Nofdm; % Eq.(5.31)|ʽ5.31146ҳ
%fprintf(' dFCFO-Esti_FFO=%8.5f-%8.5f\n', dFCFO,Esti_FFO);
% MSE = MSE + (CFO_est-FCFO)*(CFO_est-CFO);