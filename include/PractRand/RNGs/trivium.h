#pragma once

#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

namespace PractRand::RNGs {
		namespace Raw {
			//implemented in RNGs/trivium.cpp
			class trivium {
			public:
				static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_1;
				static constexpr int OUTPUT_BITS = 64;
				static constexpr int FLAGS = FLAG::ENDIAN_SAFE | FLAG::CRYPTOGRAPHIC_SECURITY | FLAG::USES_SPECIFIED;
			protected:
				uint64_t a[2], b[2], c[2];
			public:
				trivium() = default;
				~trivium();
				trivium(const trivium&) = delete;
				trivium& operator=(const trivium&) = delete;
				trivium(trivium&&) = delete;
				trivium& operator=(trivium&&) = delete;
				uint64_t raw64();
				void seed(const uint8_t* seed_and_iv, int length);//(length should not exceed 20) - standard algorithm for Trivium, not a good match for PractRand
				void seed(uint64_t seed_low, uint64_t seed_high = 0);//Triviums standard seeding algorithm adapted to PractRand interface
				void seed_fast(uint64_t s1, uint64_t s2, int quality = 9);//simplified algorithm, variable amount of outputs skipped (6-7 for LQ, 8-10 for HQ, 18+ for crypto)
				void seed(vRNG* seeder_rng);
				void walk_state(StateWalkingObject* walker);
				static void self_test();
			};
		}

		namespace Polymorphic {
			class trivium final : public vRNG64 {
				PRACTRAND_POLYMORPHIC_RNG_BASICS_H(trivium)
				void seed(uint64_t seed_low, uint64_t seed_high) override;
				void seed_fast(uint64_t s) override;
				void seed(const uint8_t* seed_and_iv, int length);//length should not exceed 18
				void seed(vRNG* seeder_rng) override;
			};
		}
		PRACTRAND_LIGHT_WEIGHT_RNG(trivium)
}
