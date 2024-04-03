#include "gf2x.h"
#include <cstdint>

/* just in case we need it. But honestly I don't think we will */
cxx_mp2x::operator uint64_t() const
{
#if GMP_LIMB_BITS == 64
    return mpz_get_ui(x);
#elif 64 % GMP_LIMB_BITS == 0
    uint64_t z = 0;
    for(int i = 0, j = 0 ; i < 64 ; i += GMP_LIMB_BITS, j++) {
        z ^= ((uint64_t) mpz_getlimbn(x, j)) << i;
    }
    return z;
#else
#error "unexpected situation"
#endif
}

