/*
 *  SPDX-License-Identifier: MIT
 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include "randomness.h"
#include "macros.h"

#if defined(HAVE_RANDOMBYTES) || defined(SUPERCOP)
#if defined(PQCLEAN)
// randombytes from the PQClean
extern void randombytes(uint8_t* x, size_t xlen);
#else
// randombytes from the NIST framework / SUPERCOP
extern void randombytes(unsigned char* x, unsigned long long xlen);
#endif

int rand_bytes(uint8_t* dst, size_t len) {
  randombytes(dst, len);
  return 0;
}
#elif defined(OQS)
#include <oqs/rand.h>

int rand_bytes(uint8_t* dst, size_t len) {
  OQS_randombytes(dst, len);
  return 0;
}
#else

#if (defined(HAVE_SYS_RANDOM_H) && defined(HAVE_GETRANDOM)) ||                                     \
    (defined(__linux__) && GLIBC_CHECK(2, 25))
#include <sys/random.h>
#include <errno.h>

int rand_bytes(uint8_t* dst, size_t len) {
  while (len) {
    const size_t chunk_size = MIN(256, len);
    const ssize_t ret       = getrandom(dst, chunk_size, 0);
    if (ret < 0) {
      if (errno == EINTR) {
        continue;
      }
      return FAEST_ERROR_RAND_BACKEND;
    }

    if (ret == 0) {
      return FAEST_ERROR_RAND_BACKEND;
    }

    dst += ret;
    len -= ret;
  }
  return 0;
}
#elif defined(HAVE_ARC4RANDOM_BUF)
#include <stdlib.h>

int rand_bytes(uint8_t* dst, size_t len) {
  arc4random_buf(dst, len);
  return 0;
}
#elif defined(__APPLE__) && defined(HAVE_APPLE_FRAMEWORK)
#include <Security/Security.h>

int rand_bytes(uint8_t* dst, size_t len) {
  if (SecRandomCopyBytes(kSecRandomDefault, len, dst) == errSecSuccess) {
    return 0;
  }
  return FAEST_ERROR_RAND_BACKEND;
}
#elif defined(__linux__) || defined(__APPLE__) || defined(__FreeBSD__) || defined(__NETBSD__) ||   \
    defined(__NetBSD__)
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <errno.h>

#if defined(__linux__)
#include <linux/version.h>
#if LINUX_VERSION_CODE >= KERNEL_VERSION(5, 6, 0)
#define FAEST_USE_DEV_RANDOM
#else
#include <poll.h>
#endif
#endif

#if !defined(O_NOFOLLOW)
#define O_NOFOLLOW 0
#endif
#if !defined(O_CLOEXEC)
#define O_CLOEXEC 0
#endif

static int open_random_device(const char* path) {
  int fd;
  while ((fd = open(path, O_RDONLY | O_NOFOLLOW | O_CLOEXEC, 0)) == -1) {
    // check if we should restart
    if (errno != EINTR) {
      return -1;
    }
  }
#if O_CLOEXEC == 0
  const int flags = fcntl(fd, F_GETFD);
  if (flags == -1 || fcntl(fd, F_SETFD, flags | FD_CLOEXEC) == -1) {
    close(fd);
    return -1;
  }
#endif
  return fd;
}

int rand_bytes(uint8_t* dst, size_t len) {
  if (!len) {
    return 0;
  }

#if defined(FAEST_USE_DEV_RANDOM)
  const int fd = open_random_device("/dev/random");
#else
  // before Linux 5.6, check if /dev/random is ready and only then use /dev/urandom
#if defined(__linux__)
  const int random_fd = open_random_device("/dev/random");
  if (random_fd == -1) {
    return FAEST_ERROR_RAND_BACKEND;
  }

  struct pollfd pfd = {random_fd, POLLIN, 0};
  int poll_ret;
  do {
    poll_ret = poll(&pfd, 1, -1);
  } while (poll_ret == -1 && (errno == EINTR || errno == EAGAIN));
  close(random_fd);

  if (poll_ret != 1 || !(pfd.revents & POLLIN) || (pfd.revents & (POLLERR | POLLHUP | POLLNVAL))) {
    return FAEST_ERROR_RAND_BACKEND;
  }
#endif

  const int fd = open_random_device("/dev/urandom");
#endif
  if (fd == -1) {
    return FAEST_ERROR_RAND_BACKEND;
  }

  while (len) {
    const size_t chunk_size = MIN(SIZE_MAX >> 1, len);
    const ssize_t ret       = read(fd, dst, chunk_size);
    if (ret == -1) {
      if (errno == EAGAIN || errno == EINTR) {
        // retry
        continue;
      }
      close(fd);
      return FAEST_ERROR_RAND_BACKEND;
    }

    if (ret == 0) {
      close(fd);
      return FAEST_ERROR_RAND_BACKEND;
    }

    dst += ret;
    len -= ret;
  }

  close(fd);
  return 0;
}
#elif defined(_WIN16) || defined(_WIN32) || defined(_WIN64)
#include <windows.h>

int rand_bytes(uint8_t* dst, size_t len) {
  if (len > ULONG_MAX) {
    return FAEST_ERROR_INVALID_PARAMS;
  }
  if (!BCRYPT_SUCCESS(BCryptGenRandom(NULL, dst, (ULONG)len, BCRYPT_USE_SYSTEM_PREFERRED_RNG))) {
    return FAEST_ERROR_RAND_BACKEND;
  }
  return 0;
}
#else
#error "Unsupported OS! Please implement rand_bytes."
#endif
#endif
