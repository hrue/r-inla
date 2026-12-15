#ifndef __GMRFLib_SHA_H__
#       define __GMRFLib_SHA_H__

#       include "GMRFLib/GMRFLib.h"

#       undef __BEGIN_DECLS
#       undef __END_DECLS
#       ifdef __cplusplus
#              define __BEGIN_DECLS extern "C" {
#              define __END_DECLS }
#       else
#              define __BEGIN_DECLS			       /* empty */
#              define __END_DECLS			       /* empty */
#       endif

#       include <stddef.h>
#       include <stddef.h>
#       include <stdint.h>
#       include <stdio.h>
#       include <stdlib.h>
#       include <string.h>
#       include <assert.h>

__BEGIN_DECLS
// if INLA_WITH_OPENSSL is defined, then the implementation in openssl's library: libcrypto, is used. otherwise, the stand-alone
// implementation in sha.c is used and we avoid the openssl dependency
#       if defined(INLA_WITH_OPENSSL)
#              define OPENSSL_SUPPRESS_DEPRECATED 1
#              include <openssl/sha.h>
#              define GMRFLib_SHA_Init       SHA256_Init
#              define GMRFLib_SHA_Update     SHA256_Update
#              define GMRFLib_SHA_Final      SHA256_Final_wrap
void SHA256_Final_wrap(SHA256_CTX * ctx, uint8_t * hash);

#       else
    typedef struct {
	uint32_t state[8];
	uint64_t bitlen;
	uint8_t buffer[64];
	uint32_t buflen;
} SHA256_CTX;

void sha256_init(SHA256_CTX * ctx);
void sha256_update(SHA256_CTX * ctx, const uint8_t * data, size_t len);
void sha256_final(SHA256_CTX * ctx, uint8_t * hash);
void GMRFLib_SHA256_test(void);


#              define GMRFLib_SHA_Init       sha256_init
#              define GMRFLib_SHA_Update     sha256_update
#              define GMRFLib_SHA_Final      sha256_final
#       endif

#       define GMRFLib_SHA_TP         SHA256_CTX
#       define GMRFLib_SHA_DIGEST_LEN 32L
#       define GMRFLib_SHA_UPDATE_LEN 64L
#       define GMRFLib_SHA_UPDATE_CORE(_x, _len, _type, _c) \
	if ((_len) > 0) {						\
		size_t len_ = (_len) * sizeof(_type);			\
		size_t n_ = (size_t) len_ / GMRFLib_SHA_UPDATE_LEN;	\
		size_t m_ = len_ - (n_) * GMRFLib_SHA_UPDATE_LEN;	\
		unsigned char *xx = (unsigned char *) (_x);		\
		for(size_t i_ = 0; i_ < (n_); i_++) {			\
			GMRFLib_SHA_Update(&(_c), (const void *) (xx + i_ * GMRFLib_SHA_UPDATE_LEN), (size_t) GMRFLib_SHA_UPDATE_LEN); \
		}							\
		if (m_) {						\
			GMRFLib_SHA_Update(&(_c), (const void *) (xx + (n_) * GMRFLib_SHA_UPDATE_LEN), m_); \
		}							\
	}
#       define GMRFLib_SHA_IUPDATE(_x, _len, _c) GMRFLib_SHA_UPDATE_CORE(_x, _len, int, _c)
#       define GMRFLib_SHA_DUPDATE(_x, _len, _c) GMRFLib_SHA_UPDATE_CORE(_x, _len, double, _c)

void GMRFLib_SHA_Final_Fix(unsigned char *md);
void GMRFLib_SHA256_test(void);

__END_DECLS
#endif
