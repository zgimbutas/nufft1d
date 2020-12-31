cc Copyright (C) 2004-2009: Leslie Greengard and June-Yub Lee 
cc Contact: greengard@cims.nyu.edu
cc 
cc This software is being released under a FreeBSD license
cc (see license.txt in this directory).
c
      program testfft
      implicit none
c
c --- local variables
c
      integer i,ier,iflag,j,k1,mx,ms,nj, lw,lused
      parameter (mx=12 800 000)
      real*8 xj(mx), sk(mx), second, omp_get_wtime
      real*8 err,eps,pi,t1,t2
      parameter (pi=3.141592653589793238462643383279502884197d0)
      complex*16 cj(mx),cj0(mx),cj1(mx)
      complex*16 fk0(mx),fk1(mx)
      real *8, allocatable :: w(:)

      allocate(w(2*mx+2*15*mx))
      lw = 2*mx+2*15*mx

c
c     --------------------------------------------------
c     create some test data
c     --------------------------------------------------
      ms = 90*1
      nj = 128*10000
      do k1 = -nj/2, (nj-1)/2
         j = k1+nj/2+1
         xj(j) = pi * dcos(-pi*j/nj)
         cj(j) = dcmplx( dsin(pi*j/nj), dcos(pi*j/nj))
      enddo
c
c     --------------------------------------------------
c     start tests
c     --------------------------------------------------
c
      iflag = 1
      print*,' Start 1D testing: ', ' nj =',nj, ' ms =',ms
      do i = 0,3
         if (i.eq.0) eps=1d-2
         if (i.eq.1) eps=1d-4
         if (i.eq.2) eps=1d-8
         if (i.eq.3) eps=1d-12
         if (i.eq.4) eps=1d-16
c extended/quad precision tests
         if (i.eq.5) eps=1d-20
         if (i.eq.6) eps=1d-24
         if (i.eq.7) eps=1d-28
         if (i.eq.8) eps=1d-32
	 print*,' '
  	 print*,' Requested precision eps =',eps
	 print*,' '
c
c     -----------------------
c     call 1D Type1 method
c     -----------------------
c
         t1=second()
c$         t1=omp_get_wtime()
         call nufft1dkbi(nj,xj,eps,ms,ier,w,lw,lused)
         t2=second()
c$         t2=omp_get_wtime()
         write(*,*) 'init=*',t2-t1
         t1=second()
c$         t1=omp_get_wtime()
         call nufft1dkbi(nj,xj,eps,ms,ier,w,lw,lused)
         t2=second()
c$         t2=omp_get_wtime()
         write(*,*) 'init=*',t2-t1

         t1=second()
c$         t1=omp_get_wtime()
         call dirft1d1(nj,xj,cj,iflag, ms,fk0)
         t2=second()
c$         t2=omp_get_wtime()
         write(*,*) 'time, direct=*',t2-t1

         t1=second()
c$         t1=omp_get_wtime()
         call nufft1d1f90(nj,xj,cj,iflag,eps, ms,fk1,ier)
         t2=second()
c$         t2=omp_get_wtime()
         write(*,*) 'time, gs=*',t2-t1
        
         call errcomp(fk0,fk1,ms,err)
         print *,' ier = ',ier
         print *,' type 1 error = ',err

         t1=second()
c$         t1=omp_get_wtime()
         call nufft1d1f90kbw(nj,xj,cj,iflag,eps, ms,fk1,ier,w)
         t2=second()
c$         t2=omp_get_wtime()
         write(*,*) 'time, kb=*',t2-t1
        
         call errcomp(fk0,fk1,ms,err)
         print *,' ier = ',ier
         print *,' type 1 error = ',err

         
c         
c     -----------------------
c     call 1D Type2 method
c     -----------------------
c
         t1=second()
c$         t1=omp_get_wtime()
         call dirft1d2(nj,xj,cj0,iflag, ms,fk0,ier)
         t2=second()
c$         t2=omp_get_wtime()
         write(*,*) 'time, direct=*',t2-t1

         t1=second()        
c$         t1=omp_get_wtime()
         call nufft1d2f90(nj,xj,cj1,iflag, eps, ms,fk0,ier)
         t2=second()
c$         t2=omp_get_wtime()
         write(*,*) 'time, gs=*',t2-t1

         call errcomp(cj0,cj1,nj,err)
         print *,' ier = ',ier
         print *,' type 2 error = ',err

         t1=second()        
c$         t1=omp_get_wtime()
         call nufft1d2f90kbw(nj,xj,cj1,iflag, eps, ms,fk0,ier,w)
         t2=second()
c$         t2=omp_get_wtime()
         write(*,*) 'time, kb=*',t2-t1

         call errcomp(cj0,cj1,nj,err)
         print *,' ier = ',ier
         print *,' type 2 error = ',err


ccc         cycle
c
c     -----------------------
c     call 1D Type3 method
c     -----------------------
         do k1 = 1, ms
            sk(k1) = 48*dcos(k1*pi/ms)
         enddo
            
         t1=second()        
c$         t1=omp_get_wtime()
         call dirft1d3(nj,xj,cj0,iflag, ms,sk,fk0)
c$         t2=omp_get_wtime()
         write(*,*) 'time, direct=*',t2-t1

         t1=second()        
c$         t1=omp_get_wtime()
         call nufft1d3f90(nj,xj,cj0,iflag,eps, ms,sk,fk1,ier)
c$         t2=omp_get_wtime()
         write(*,*) 'time, gs=*',t2-t1
         
         call errcomp(fk0,fk1,ms,err)
         print *,' ier = ',ier
         print *,' type 3 error = ',err
      enddo
      stop
      end
c
c
c
c
c
      subroutine errcomp(fk0,fk1,n,err)
      implicit none
      integer k,n
      complex*16 fk0(n), fk1(n)
      real *8 salg,ealg,err
c
      ealg = 0d0
      salg = 0d0
      do k = 1, n
         ealg = ealg + cdabs(fk1(k)-fk0(k))**2
         salg = salg + cdabs(fk0(k))**2
      enddo
      err =sqrt(ealg/salg)
      return
      end
