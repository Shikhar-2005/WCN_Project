function CFO_est=CFO_CP(y,Nfft,Ng)
% Time-domain CFO estimation based on CP (Cyclic Prefix)
% CPʱCFO



nn=1:Ng; 
CFO_est = angle(y(nn+Nfft)*y(nn)')/(2*pi);  % Eq.(5.23){ԭΪ5.27ϲ}|ʽ5.23144ҳ
% MSE = MSE + (CFO_est-CFO)*(CFO_est-CFO);