function [fk,ier]=nucost1d1(nj,xj,cj,iflag,eps,ms)
%NUCOST1D1: Nonuniform FFT in R^1 - Type 1.
%
%  [FK,IER] = NUCOST1D1(NJ,XJ,CJ,IFLAG,EPS,MS);
%
%               1  nj
%     fk(k1) = -- SUM cj(j) cos(k1 xj(j)) 
%              nj j=1
%
%     for 0 <= k1 <= ms/2
%
%     If (iflag .ge.0) the + sign is used in the exponential.
%     If (iflag .lt.0) the - sign is used in the exponential.
%
%  Input parameters:
%
%     nj     number of sources   (integer)
%     xj     location of sources (real *8)
%
%            on interval [-pi,pi].
%
%     cj     strengths of sources (real *8)
%     iflag  determines sign of FFT (see above)
%     eps    precision request  (between 1.0e-15 and 1.0e-1)
%     ms     number of Fourier modes computed (0 to ms/2 )
%                 
%  Output parameters:
%
%     fk     Fourier transform values (real *8)
%     ier    error return code   
%            ier = 0  => normal execution.
%            ier = 1  => precision eps requested is out of range.
%
%

fk=zeros(ms/2+1,1);
ier=0;

mex_id_ = 'nucost1d1f90(i int[x], i double[], i double[], i int[x], i double[x], i int[x], io double[], io int[x])';
[fk, ier] = nufft1d(mex_id_, nj, xj, cj, iflag, eps, ms, fk, ier, 1, 1, 1, 1, 1);


