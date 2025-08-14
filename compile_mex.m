if( is_octave() ),
  mex -c nufft1df90.f nufft1dvf90.f dirft1d.f dfft.f next235.f
  mex nufft1d.c nufft1df90.o nufft1dvf90.o dirft1d.o dfft.o next235.o
else
  mex -c -compatibleArrayDims nufft1df90.f nufft1dvf90.f dirft1d.f dfft.f next235.f
  mex nufft1d.c nufft1df90.o nufft1dvf90.o dirft1d.o dfft.o next235.o
end
