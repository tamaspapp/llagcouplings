# Cache fftwtools' function pointers once on load (src/fftw_shim.cpp)
.fftw_ptrs <- new.env(parent = emptyenv())

.onLoad <- function(libname, pkgname) {
  requireNamespace("fftwtools", quietly = TRUE) # ensure its DLL is loaded before symbol lookup
  assign("r2c", getNativeSymbolInfo("cmvfft_r2c", PACKAGE = "fftwtools")$address, envir = .fftw_ptrs)
  assign("c2r", getNativeSymbolInfo("cmvfft_c2r", PACKAGE = "fftwtools")$address, envir = .fftw_ptrs)
}
