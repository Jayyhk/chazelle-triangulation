#include "submap/shielding.h"
#include "support/cases.h"

#include <cassert>

using namespace chazelle;

namespace {

void check_properties() {
    for (int a = 0; a <= 1; ++a) {
        for (int b = 0; b <= 1; ++b) {
            if (b && !a)
                continue;
            for (int eq = 0; eq <= 1; ++eq) {
                if (!(a && b) && eq)
                    continue;
                const std::size_t n = shielding_piece_count(a != 0, b != 0, eq != 0);
                const std::size_t points = !a ? 0u : (!b ? 1u : (eq ? 1u : 2u));
                assert(n == 1 + points &&
                       "[C91 §2.5 Lemma 2.4 tex 153]: the distinct points among a' and b' "
                       "subdivide A into one, two, or three connected curves");
            }
        }
    }
}

}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(argc, argv, {{"properties", check_properties}});
}
