#pragma once

#include <exception>
#include <stdexcept>
#include <string>

#ifndef RUCKIG_HAS_EXCEPTIONS
#if defined(__cpp_exceptions) || defined(__EXCEPTIONS) || defined(_CPPUNWIND)
#define RUCKIG_HAS_EXCEPTIONS 1
#else
#define RUCKIG_HAS_EXCEPTIONS 0
#endif
#endif


namespace ruckig {

//! The base class for all exceptions
struct RuckigError: public std::runtime_error {
    explicit RuckigError(const std::string& message): std::runtime_error("\n[ruckig] " + message) { }
};

}
