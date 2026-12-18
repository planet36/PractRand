#pragma once

#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

namespace PractRand::RNGs {
		namespace Raw {
			class efiix64x48 {
			public:
				static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_1;
				static constexpr int OUTPUT_BITS = 64;
				static constexpr int FLAGS = FLAG::USES_SPECIFIED | FLAG::USES_INDIRECTION | FLAG::USES_CYCLIC_BUFFER | FLAG::ENDIAN_SAFE;
			protected:
				using Word = uint64_t;
				static constexpr int ITERATION_SIZE_L2 = 5;
				static constexpr int ITERATION_SIZE = 1 << ITERATION_SIZE_L2;
				static constexpr int INDIRECTION_SIZE_L2 = 4;
				static constexpr int INDIRECTION_SIZE = 1 << INDIRECTION_SIZE_L2;
				Word indirection_table[INDIRECTION_SIZE], iteration_table[ITERATION_SIZE];
				Word i, a, b, c;
			public:
				efiix64x48() = default;
				~efiix64x48();
				efiix64x48(const efiix64x48&) = delete;
				efiix64x48& operator=(const efiix64x48&) = delete;
				efiix64x48(efiix64x48&&) = delete;
				efiix64x48& operator=(efiix64x48&&) = delete;
				uint64_t raw64();
				void seed(uint64_t s1, uint64_t s2, uint64_t s3, uint64_t s4);
				//seed_high goes in the second word, so a seed that fits in 64 bits gives the same state
				//as before
				void seed(uint64_t seed_low, uint64_t seed_high = 0) {
					seed(seed_low, seed_low ^ seed_high, seed_low, seed_low);
				}
				//void seed(vRNG* source_rng);
				void walk_state(StateWalkingObject* walker);
			};
		}

		namespace Polymorphic {
			class efiix64x48 final : public vRNG64 {
				PRACTRAND_POLYMORPHIC_RNG_BASICS_H(efiix64x48)
				void seed(uint64_t s1, uint64_t s2, uint64_t s3, uint64_t s4);
				void seed(uint64_t seed_low, uint64_t seed_high) override;
				//void seed(vRNG* seeder_rng) override;
			};
		}
		PRACTRAND_LIGHT_WEIGHT_RNG(efiix64x48)
}
