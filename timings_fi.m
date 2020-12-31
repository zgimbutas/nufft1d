addpath('~/bitbucket/finufft/matlab')

tic
ms = 90*1
nj = 128*10000
k1 = [-nj/2: (nj-1)/2];
j = k1+nj/2+1;

xj = pi * cos(-pi*j/nj);
cj = complex( sin(pi*j/nj), cos(pi*j/nj));

toc

format shorte

iflag = +1;

disp('=== direct ===')
tic
fk0 = dirft1d1(nj,xj,cj,iflag,ms)*nj;
toc

tic
cj0 = dirft1d2(nj,xj,iflag,ms,fk0);
toc


disp('=== type 1 ===')
eps = 1e-2
tic
  fk1 = finufft1d1(xj,cj,iflag,eps,ms);
toc

%%abs_error=norm(fk0-fk1,2)
rel_error=norm(fk0-fk1,2)/norm(fk0,2)

eps = 1e-4
tic
  fk1 = finufft1d1(xj,cj,iflag,eps,ms);
toc

%%abs_error=norm(fk0-fk1,2)
rel_error=norm(fk0-fk1,2)/norm(fk0,2)

eps = 1e-8
tic
  fk1 = finufft1d1(xj,cj,iflag,eps,ms);
toc

%%abs_error=norm(fk0-fk1,2)
rel_error=norm(fk0-fk1,2)/norm(fk0,2)

eps = 1e-12
tic
  fk1 = finufft1d1(xj,cj,iflag,eps,ms);
toc

%%abs_error=norm(fk0-fk1,2)
rel_error=norm(fk0-fk1,2)/norm(fk0,2)


disp('=== type 2 ===')
eps = 1e-2
tic
  cj1 = finufft1d2(xj,iflag,eps,fk0);
toc

%%abs_error=norm(cj0-cj1,2)
rel_error=norm(cj0-cj1,2)/norm(cj0,2)

eps = 1e-4
tic
  cj1 = finufft1d2(xj,iflag,eps,fk0);
toc

%%abs_error=norm(cj0-cj1,2)
rel_error=norm(cj0-cj1,2)/norm(cj0,2)

eps = 1e-8
tic
  cj1 = finufft1d2(xj,iflag,eps,fk0);
toc

%%abs_error=norm(cj0-cj1,2)
rel_error=norm(cj0-cj1,2)/norm(cj0,2)

eps = 1e-12
tic
  cj1 = finufft1d2(xj,iflag,eps,fk0);
toc

%%abs_error=norm(cj0-cj1,2)
rel_error=norm(cj0-cj1,2)/norm(cj0,2)

