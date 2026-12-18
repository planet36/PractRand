#pragma once

#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

namespace PractRand::RNGs {
		namespace Raw::NotRecommended {
			class mt19937 {
			public:
				static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_1;
				static constexpr int OUTPUT_BITS = 32;
				static constexpr int FLAGS = FLAG::OUTPUT_IS_BUFFERED | FLAG::OUTPUT_IS_HASHED | FLAG::ENDIAN_SAFE;
			protected:
				static constexpr int ARRAY_SIZE = 624;
				static constexpr int OFFSET = 397;
				uint32_t state[ARRAY_SIZE];
				uint32_t used;
				void _advance_state();
			public:
				void flush_buffers() {used = ARRAY_SIZE;}
				uint32_t raw32();
				void walk_state(StateWalkingObject* walker);

				//seeds < 2**32 use the standard MT19937 seeding algorithm
				//seeds >= 2**32 use a nonstandard MT19937 seeding algorithm
				void seed(uint64_t seed_low, uint64_t seed_high = 0);
				void seed(const uint32_t s[], int seed_length);//alternate seeding algorithm added to MT in 2002

				uint32_t untempered_raw32() {
					if ( used >= ARRAY_SIZE ) {
						_advance_state();
						return state[used++];
					}
					else { return state[used++]; }
				}
				static void self_test();
			};
		}

		namespace Polymorphic::NotRecommended {
			//PRACTRAND_POLYMORPHIC_RNG_BASICS_H, written out for a class in NotRecommended
			class mt19937 final : public vRNG32 {
			public:
				static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_ALL;
				static constexpr int OUTPUT_BITS = Raw::NotRecommended::mt19937::OUTPUT_BITS;
				static constexpr int FLAGS = Raw::NotRecommended::mt19937::FLAGS;
				Raw::NotRecommended::mt19937 implementation{};
				explicit mt19937 (uint64_t seed_low, uint64_t seed_high = 0) {seed(seed_low, seed_high);}
				explicit mt19937 (vRNG* seeder) {seed(seeder);}
				explicit mt19937 (SEED_AUTO_TYPE ) {autoseed();}
				explicit mt19937 (SEED_NONE_TYPE ) {}
				mt19937() = default;
				uint8_t  raw8 () override;
				uint16_t raw16() override;
				uint32_t raw32() override;
				uint64_t raw64() override;
				using vRNG::seed;
				[[nodiscard]] uint64_t get_flags() const override;
				[[nodiscard]] std::string get_name() const override;
				void walk_state(StateWalkingObject* walker) override;
				mt19937 (uint32_t s[], int seed_length) {seed(s, seed_length);}
				void seed(uint64_t seed_low, uint64_t seed_high) override;
				void seed(uint32_t s[], int seed_length);//alternate seeding algorithm added to MT in 2002
				void flush_buffers() override;
			};
		}
#if !defined PRACTRAND_NO_LIGHT_WEIGHT_RNGS
		namespace LightWeight::NotRecommended {
			using mt19937 = PractRand::RNGs::Adaptors::RAW_TO_LIGHT_WEIGHT_RNG<PractRand::RNGs::Raw::NotRecommended::mt19937>;
		}
#endif
}
