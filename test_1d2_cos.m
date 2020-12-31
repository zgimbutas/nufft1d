format shorte

nj = 10000;
ms = 21000;

xj = sort((rand(nj,1)*2-1)*pi);
fk = randn(ms/2+1,1);

%xj = [0:nj-1]/nj * 2*pi;
%fk = zeros(ms/2+1,1);
%fk(1) = 1;

eps = 1e-12;


iflag = 1;

tic
cj = dircost1d2(nj,xj,iflag,ms,fk);
toc

tic
cj1 = nucost1d2(nj,xj,iflag,eps,ms,fk);
toc

abs_error=norm(cj-cj1,2)
rel_error=norm(cj-cj1,2)/norm(cj,2)

