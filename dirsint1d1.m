function fk=dirsint1d1(nj,xj,cj,iflag,ms)
%DIRSINT1D1: Direct (slow) computation of nonuniform FFT in R^1 - Type 1.
%
%  FK = DIRSINT1D1(NJ,XJ,CJ,IFLAG,MS);
%
%               1  nj
%     fk(k1) = -- SUM cj(j) sin(k1 xj(j)) 
%              nj j=1
%
%     for 1 <= k1 <= (ms-1)/2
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
%     ms     number of Fourier modes computed (1 to (ms-1)/2 )
%                 
%  Output parameters:
%
%     fk     Fourier transform values (real *8)
%
%

fk=zeros(floor((ms-1)/2),1);

mex_id_ = 'dirsint1d1(i int[x], i double[], i double[], i int[x], i int[x], io double[])';
[fk] = nufft1d(mex_id_, nj, xj, cj, iflag, ms, fk, 1, 1, 1);


