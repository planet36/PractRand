#pragma once

#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

namespace PractRand::RNGs {
		namespace Raw {
			class efiix8min {
			public:
				static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_1;
				static constexpr int OUTPUT_BITS = 8;
				static constexpr int FLAGS = FLAG::USES_SPECIFIED | FLAG::USES_INDIRECTION | FLAG::USES_CYCLIC_BUFFER | FLAG::ENDIAN_SAFE;
			protected:
				using Word = uint8_t;
				static constexpr int ITERATION_SIZE_L2 = 0;
				static constexpr int ITERATION_SIZE = 1 << ITERATION_SIZE_L2;
				static constexpr int INDIRECTION_SIZE_L2 = 0;
				static constexpr int INDIRECTION_SIZE = 1 << INDIRECTION_SIZE_L2;
				//the tables stay one-element arrays so that raw8() can share efiix_algorithm
				//with the other efiix RNGs
				Word indirection_table[INDIRECTION_SIZE], iteration_table[ITERATION_SIZE];
				//Word indirection_table, iteration_table;//with array size reduced to 1, no need to declare them as arrays anymore?
				Word i, a, b, c;
			public:
				uint8_t raw8();
				void seed(uint64_t seed_low, uint64_t seed_high = 0);
				void walk_state(StateWalkingObject* walker);
				//				static void self_test();
			};
		}

		namespace Polymorphic {
			class efiix8min final : public vRNG8 {
				PRACTRAND_POLYMORPHIC_RNG_BASICS_H(efiix8min)
				void seed(uint64_t seed_low, uint64_t seed_high) override;
			};
		}
		PRACTRAND_LIGHT_WEIGHT_RNG(efiix8min)
}
