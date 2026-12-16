/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef TESTS_ZERO_MESSAGE_HPP
#define TESTS_ZERO_MESSAGE_HPP

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include <cstddef>
#include <cstdint>
#include <memory>

#if defined(HAVE_MMAP)
#include <fcntl.h>
#include <sys/mman.h>
#include <unistd.h>
#endif

namespace faest_test {
  // A read-only mapping of /dev/zero.
  class zero_message {
  public:
    static constexpr size_t message_size = size_t{1} << 31;

    zero_message() {
#if defined(HAVE_MMAP)
      const int fd = open("/dev/zero", O_RDONLY);
      if (fd >= 0) {
        void* mapping = mmap(nullptr, message_size, PROT_READ, MAP_PRIVATE, fd, 0);
        close(fd);
        if (mapping != MAP_FAILED) {
          data_ = mapping;
          return;
        }
      }
#endif
    }

    ~zero_message() {
#if defined(HAVE_MMAP)
      if (!data_) {
        munmap(const_cast<void*>(data_), message_size);
      }
#endif
    }

    zero_message(const zero_message&)            = delete;
    zero_message& operator=(const zero_message&) = delete;

    const uint8_t* data() const {
      return static_cast<uint8_t*>(data_);
    }

    constexpr size_t size() const {
      return message_size;
    }

  private:
    void* data_ = nullptr;
  };
} // namespace faest_test

#endif
