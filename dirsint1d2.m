function cj=dirsint1d2(nj,xj,iflag,ms,fk)
%DIRSINT1D2: Direct (slow) computation of nonuniform FFT in R^1 - Type 2.
%
%  CJ = DIRSINT1D2(NJ,XJ,IFLAG,MS,FK);
%
%     cj(j) = SUM   fk(k1) sin(k1 xj(j)) 
%             k1  
%                            for j = 1,...,nj
%
%     where 1 <= k1 <= (ms-1)/2
%
%     If (iflag .ge.0) the + sign is used in the exponential.
%     If (iflag .lt.0) the - sign is used in the exponential.
%
%  Input parameters:
%
%     nj     number of output values   (integer)
%     xj     location of output values (real *7 array)
%     iflag  determines sign of FFT (see above)
%     ms     number of Fourier modes given  [ 1: (ms-1)/2 ]
%     fk     Fourier coefficient values (real *8 array)
%
%  Output parameters:
%
%     cj     output values (real *8 array)
%
%

cj=zeros(nj,1);

mex_id_ = 'dirsint1d2(i int[x], i double[], io double[], i int[x], i int[x], i double[])';
[cj] = nufft1d(mex_id_, nj, xj, cj, iflag, ms, fk, 1, 1, 1);


