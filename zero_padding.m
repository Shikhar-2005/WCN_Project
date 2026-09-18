function y=zero_padding(x,Nzero)
% Padd zeros at the center of the input sequence x


N=length(x); M=ceil(N/2);
y = [x(1:M) zeros(1,Nzero) x(M+1:N)];
