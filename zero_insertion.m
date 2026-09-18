function y=zero_insertion(x,M,N)


[Nrow,Ncol]=size(x);
if nargin<3,  N=Ncol*M;  end
%y = [x(:).'; zeros(M-1,length(x))];
%y = y(:).';
y=zeros(Nrow,N);  y(:,1:M:N) = x;
%for k=1:Nrow, y(k,1:M:N)=x(k,:); end