// Build the DSP kernels and their callers together so GCC can inline across files.
#include "external/fftsg_h.c"
#include "external/fast_median.c"
#include "external/wavfile.c"
#include "ciglet.c"
