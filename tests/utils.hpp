/*
 *  SPDX-License-Identifier: MIT
 */

#ifndef TESTS_UTILS_HPP
#define TESTS_UTILS_HPP

#include <array>
#include <sstream>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <vector>

template <class T>
void print_array(const T* data, size_t len) {
  std::ostringstream formatted;
  formatted << "{";
  for (size_t s = 0; s != len; ++s) {
    formatted << "0x" << std::setw(sizeof(T) * 2) << std::setfill('0') << std::hex
              << static_cast<unsigned int>(data[s]) << ", ";
  }
  formatted << "};\n";
  std::cout << formatted.str();
}

template <class T>
void print_array(const std::vector<T>& data) {
  print_array(data.data(), data.size());
}

template <class T, size_t S>
void print_array(const std::array<T, S>& data) {
  print_array(data.data(), data.size());
}

template <class T>
void print_named_array(const char* name, const char* type_name, const T* data, size_t len) {
  std::ostringstream formatted;
  formatted << "constexpr std::array<" << type_name << ", " << len << "> " << name << "{";
  for (size_t s = 0; s != len; ++s) {
    formatted << "0x" << std::setw(sizeof(T) * 2) << std::setfill('0') << std::hex
              << static_cast<unsigned int>(data[s]) << ", ";
  }
  formatted << "};\n";
  std::cout << formatted.str();
}

template <class T>
void print_named_array(const char* name, const char* type_name, const std::vector<T>& data) {
  print_named_array(name, type_name, data.data(), data.size());
}

template <class T, size_t S>
void print_named_array(const char* name, const char* type_name, const std::array<T, S>& data) {
  print_named_array(name, type_name, data.data(), data.size());
}

template <class T, size_t S>
void print_named_array(const char* name, const char* type_name, const T (&data)[S]) {
  print_named_array(name, type_name, &data[0], S);
}

std::array<uint8_t, 64> hash_array(const uint8_t* data, size_t len);
std::array<uint8_t, 64> hash_array(const std::vector<uint8_t>& data);

void rand_bytes(std::vector<uint8_t>& v);

#endif
