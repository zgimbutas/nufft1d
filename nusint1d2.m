function [cj,ier]=nusint1d2(nj,xj,iflag,eps,ms,fk)
%NUSINT1D2: Nonuniform FFT in R^1 - Type 2.
%
%  [CJ,IER] = NUSINT1D2(NJ,XJ,IFLAG,EPS,MS,FK);
%
%     cj(j) = SUM   fk(k1) sin(k1 xj(j)) 
%             k1  
%                            for j = 1,...,nj
%
%     for 1 <= k1 <= (ms-1)/2
%
%     If (iflag .ge.0) the + sign is used in the exponential.
%     If (iflag .lt.0) the - sign is used in the exponential.
%
%  Input parameters:
%
%     nj     number of output values   (integer)
%     xj     location of output values (real *8 array)
%     iflag  determines sign of FFT (see above)
%     eps    precision request  (between 1.0e-15 and 1.0e-1)
%     ms     number of Fourier modes given  [ 1: (ms-1)/2 ]
%     fk     Fourier coefficient values (real *8 array)
%
%  Output parameters:
%
%     cj     output values (real *8 array)
%     ier    error return code   
%            ier = 0  => normal execution.
%            ier = 1  => precision eps requested is out of range.
%
%

cj=zeros(nj,1);
ier=0;

mex_id_ = 'nusint1d2f90(i int[x], i double[], io double[], i int[x], i double[x], i int[x], i double[], io int[x])';
[cj, ier] = nufft1d(mex_id_, nj, xj, cj, iflag, eps, ms, fk, ier, 1, 1, 1, 1, 1);


