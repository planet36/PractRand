#pragma once

#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

namespace PractRand {
	namespace RNGs {
		namespace Raw {
			//implemented in RNGs/mtc.cpp
			class mrc32 {// Mr. Count: or Multiply Rotate Count 32-bit PRNG
			public:
				static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_1;
				static constexpr int OUTPUT_BITS = 32;
				static constexpr int FLAGS = FLAG::ENDIAN_SAFE | FLAG::USES_SPECIFIED | FLAG::USES_MULTIPLICATION;
			protected:
				uint32_t a, b, counter;
			public:
				uint32_t raw32();
				void seed(uint64_t seed_value);
				void seed(uint64_t seed_low, uint64_t seed_high);//only the bottom 64 bits are actually used
				void walk_state(StateWalkingObject* walker);
			};
		}

		namespace Polymorphic {
			class mrc32 : public vRNG32 {
				PRACTRAND__POLYMORPHIC_RNG_BASICS_H(mrc32)
				void seed(uint64_t seed_low, uint64_t seed_high = 0) override;
			};
		}
		PRACTRAND__LIGHT_WEIGHT_RNG(mrc32)
	}
}
