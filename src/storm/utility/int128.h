#pragma once

namespace storm {

// 128-bit integers are not part of the C++ standard, but supported by all compilers that we support.
// Other code should only use the types below instead of the compiler-specific ones.
// The __extension__ keyword disables warnings about the use of non-standard types.
__extension__ typedef __int128 int128_t;
__extension__ typedef unsigned __int128 uint128_t;

}  // namespace storm
