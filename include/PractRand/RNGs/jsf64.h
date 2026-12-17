#pragma once

#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

namespace PractRand {
	namespace RNGs {
		namespace Raw {
			//implemented in RNGs/jsf.cpp
			class jsf64 {
			public:
				static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_1;
				static constexpr int OUTPUT_BITS = 64;
				static constexpr int FLAGS = FLAG::USES_SPECIFIED | FLAG::ENDIAN_SAFE;
			protected:
				uint64_t a, b, c, d;
			public:
				uint64_t raw64();
				void seed(uint64_t seed_low, uint64_t seed_high = 0);
				void seed_fast(uint64_t s);
				void walk_state(StateWalkingObject* walker);
				static void self_test();
			};
		}

		namespace Polymorphic {
			class jsf64 : public vRNG64 {
				PRACTRAND__POLYMORPHIC_RNG_BASICS_H(jsf64)
				void seed(uint64_t seed_low, uint64_t seed_high = 0) override;
				void seed_fast(uint64_t s) override;
			};
		}
		PRACTRAND__LIGHT_WEIGHT_RNG(jsf64)
	}
}
