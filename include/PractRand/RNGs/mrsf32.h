#pragma once

#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

namespace PractRand {
	namespace RNGs {
		namespace Raw {
			//implemented in RNGs/mtsf.cpp
			class mrsf32 {// Mrs. Fast 32: Multiply Rotate Small Fast 32-bit PRNG
			public:
				static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_1;
				static constexpr int OUTPUT_BITS = 32;
				static constexpr int FLAGS = FLAG::ENDIAN_SAFE | FLAG::USES_SPECIFIED | FLAG::USES_MULTIPLICATION;
			protected:
				uint32_t a, b;
			public:
				uint32_t raw32();
				void seed(uint64_t seed_low, uint64_t seed_high = 0);
				void seed_fast(uint64_t s);
				void walk_state(StateWalkingObject* walker);
			};
		}

		namespace Polymorphic {
			class mrsf32 : public vRNG32 {
				PRACTRAND__POLYMORPHIC_RNG_BASICS_H(mrsf32)
				void seed(uint64_t seed_low, uint64_t seed_high = 0) override;
				void seed_fast(uint64_t s) override;
			};
		}
		PRACTRAND__LIGHT_WEIGHT_RNG(mrsf32)

	}
}
