// Conditioning study: which registered functionals expose a second-derivative tier, and how wide.
#include "excgrid/kernel.hpp"
#include <cstdio>
int main() {
  for (auto name : excgrid::FunctionalNames()) {
    const auto* f = excgrid::FindFunctional(name);
    std::printf("%-10.*s required=%u second=%u (active %zu) third=%u\n", int(name.size()), name.data(),
                unsigned(f->RequiredMask().bits), unsigned(f->SecondDerivativeMask().bits),
                f->SecondDerivativeMask().ActiveCount(), unsigned(f->ThirdDerivativeMask().bits));
  }
}
