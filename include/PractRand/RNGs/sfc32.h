#pragma once

namespace PractRand {
	namespace RNGs {
		namespace Raw {
			//implemented in RNGs/sfc.cpp
			class sfc32 {
			public:
				enum {
					OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_1,
					OUTPUT_BITS = 32,
					FLAGS = FLAG::ENDIAN_SAFE | FLAG::USES_SPECIFIED
				};
			protected:
				uint32_t a, b, c, counter;
			public:
				uint32_t raw32();
				void seed(uint64_t seed_low, uint64_t seed_high = 0);
				void seed_fast(uint64_t s);
				void walk_state(StateWalkingObject *walker);
			};
		}

		namespace Polymorphic {
			class sfc32 : public vRNG32 {
				PRACTRAND__POLYMORPHIC_RNG_BASICS_H(sfc32)
				void seed(uint64_t seed_low, uint64_t seed_high = 0);
				void seed_fast(uint64_t s);
			};
		}
		PRACTRAND__LIGHT_WEIGHT_RNG(sfc32)
	}
}
