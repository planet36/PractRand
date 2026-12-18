#pragma once

#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

namespace PractRand::RNGs {
		namespace Raw {
			class efiix32x48 {
			public:
				static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_1;
				static constexpr int OUTPUT_BITS = 32;
				static constexpr int FLAGS = FLAG::USES_SPECIFIED | FLAG::USES_INDIRECTION | FLAG::USES_CYCLIC_BUFFER | FLAG::ENDIAN_SAFE;
			protected:
				using Word = uint32_t;
				static constexpr int ITERATION_SIZE_L2 = 5;
				static constexpr int ITERATION_SIZE = 1 << ITERATION_SIZE_L2;
				static constexpr int INDIRECTION_SIZE_L2 = 4;
				static constexpr int INDIRECTION_SIZE = 1 << INDIRECTION_SIZE_L2;
				Word iteration_table[ITERATION_SIZE], indirection_table[INDIRECTION_SIZE];
				Word i, a, b, c;
			public:
				efiix32x48() = default;
				~efiix32x48();
				efiix32x48(const efiix32x48&) = delete;
				efiix32x48& operator=(const efiix32x48&) = delete;
				efiix32x48(efiix32x48&&) = delete;
				efiix32x48& operator=(efiix32x48&&) = delete;
				uint32_t raw32();
				//seed_high goes in the second word, so a seed that fits in 64 bits gives the same state
				//as before
				void seed(uint64_t seed_low, uint64_t seed_high = 0) {
					seed(seed_low, seed_low ^ seed_high, seed_low, seed_low);
				}
				void seed(uint64_t s1, uint64_t s2, uint64_t s3, uint64_t s4);
				//void seed(vRNG* source_rng);
				void walk_state(StateWalkingObject* walker);
			};
		}

		namespace Polymorphic {
			class efiix32x48 final : public vRNG32 {
				PRACTRAND_POLYMORPHIC_RNG_BASICS_H(efiix32x48)
				//void seed(const uint32_t *seeds, int num_seeds, int seeding_quality=4) {implementation.seed(seeds, num_seeds, seeding_quality);}
				void seed(uint64_t seed_low, uint64_t seed_high) override;
				void seed(uint64_t s1, uint64_t s2, uint64_t s3, uint64_t s4);
				//void seed(vRNG* seeder_rng) override;
			};
		}
		PRACTRAND_LIGHT_WEIGHT_RNG(efiix32x48)
}
