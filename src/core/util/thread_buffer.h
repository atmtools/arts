#pragma once

namespace arts {
/** The buffer of the calling thread of type T, made on its first use and kept until the thread ends
 *
 * It keeps its allocations from one use to the next, so that repeated calls do not allocate.  Every thread has its
 * own, so threads never share one.  On a thread, a use lasts from filling it to the last use of what it was filled
 * with, and must not overlap another use of the buffer of T, as the other use refills it, and may reallocate it under
 * views of it.  Nothing checks this.
 */
template <typename T> T& thread_buffer() {
  thread_local T out{};
  return out;
}
}  // namespace arts
