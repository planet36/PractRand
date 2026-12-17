#pragma once

#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

namespace PractRand {
	namespace RNGs {
		namespace Raw {
			//implemented in RNGs/mtsf.cpp
			class mrsf64 {// Mrs. Fast 64: Multiply Rotate Small Fast 64-bit PRNG
			public:
				static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_1;
				static constexpr int OUTPUT_BITS = 64;
				static constexpr int FLAGS = FLAG::ENDIAN_SAFE | FLAG::USES_SPECIFIED | FLAG::USES_MULTIPLICATION;
			protected:
				uint64_t a, b;
			public:
				uint64_t raw64();
				void seed(uint64_t seed_low, uint64_t seed_high = 0);
				void seed_fast(uint64_t s);
				void walk_state(StateWalkingObject* walker);
			};
		}

		namespace Polymorphic {
			class mrsf64 : public vRNG64 {
				PRACTRAND__POLYMORPHIC_RNG_BASICS_H(mrsf64)
				void seed(uint64_t seed_low, uint64_t seed_high = 0) override;
				void seed_fast(uint64_t s) override;
			};
		}
		PRACTRAND__LIGHT_WEIGHT_RNG(mrsf64)
	}
}
