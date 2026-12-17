#pragma once

#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

namespace PractRand {
	namespace RNGs {
		namespace Raw {
			//implemented in RNGs/mrc.cpp
			class mrc16 {// Mr. Count: or Multiply Rotate Count 16-bit PRNG
			public:
				static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_1;
				static constexpr int OUTPUT_BITS = 16;
				static constexpr int FLAGS = FLAG::ENDIAN_SAFE | FLAG::USES_SPECIFIED | FLAG::USES_MULTIPLICATION;
			protected:
				uint16_t a, b, counter;
			public:
				uint16_t raw16();
				void seed(uint64_t seed_low, uint64_t seed_high = 0);
				void walk_state(StateWalkingObject* walker);
			};
		}

		namespace Polymorphic {
			class mrc16 : public vRNG16 {
				PRACTRAND__POLYMORPHIC_RNG_BASICS_H(mrc16)
				void seed(uint64_t seed_low, uint64_t seed_high = 0) override;
			};
		}
		PRACTRAND__LIGHT_WEIGHT_RNG(mrc16)
	}
}
