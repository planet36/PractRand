#pragma once

#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

#if 1
namespace PractRand {
	namespace RNGs {
		namespace Adaptors {
			template<class base_rng> class RAW_TO_LIGHT_WEIGHT_RNG;


			namespace _Internal {
				template<int bits, class base_rng> class ADAPT_OUTPUT_1_TO_ALL;//adds support for all raw output formats (8, 16, 32, and 64 bit output), requires support for one of those already
				template<bool needs_integer_seeding, class base_rng> class ADAPT_SEEDING;//adds support for autoseeding & the like, optionally adds a crude form of seeding from integers
				template<class base_rng> class ADD_DISTRIBUTIONS;//adds support for uniform interger & floating-point distributions, requires support for all raw output bits

				template<bool needs_seeding, class base_rng> class NORMALIZE_SEEDING;//many light-weight RNGs already support seeding
				template<int output_type, int output_bits, class base_rng> class NORMALIZE_OUTPUT;//different RNGs need different output formats added, some don't even need any added

				template<class base_rng> class ADAPT_SEEDING<true, base_rng> : public base_rng {
				public:
					static constexpr int FLAGS = (base_rng::FLAGS & ~RNGs::FLAG::NEEDS_GENERIC_SEEDING);
					using base_rng_type = base_rng;
					void seed(uint64_t seed_low, uint64_t seed_high) {StateWalkingObject* walker = Internals::int_to_rng_seeder(seed_low, seed_high); this->walk_state(walker); delete walker;}
					void seed(vRNG* seeder){ StateWalkingObject* walker = Internals::vrng_to_rng_seeder(seeder); this->walk_state(walker); delete walker; }
					void autoseed()        { StateWalkingObject* walker = Internals::get_autoseeder(this); this->walk_state(walker); delete walker; }
				};
				template<class base_rng> class ADAPT_SEEDING<false, base_rng> : public base_rng {
				public:
					static constexpr int FLAGS = (base_rng::FLAGS & ~RNGs::FLAG::NEEDS_GENERIC_SEEDING);
					using base_rng_type = base_rng;
					using base_rng_type::seed;
					void seed(vRNG* seeder){ StateWalkingObject* walker = Internals::vrng_to_rng_seeder(seeder); this->walk_state(walker); delete walker; }
					void autoseed()        { StateWalkingObject* walker = Internals::get_autoseeder(this); this->walk_state(walker); delete walker; }
				};

				template<class base_rng> class ADAPT_OUTPUT_1_TO_ALL<8, base_rng> : public base_rng {
				public:
					static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_ALL;
					using base_rng_type = base_rng;
					uint16_t raw16() {return this->raw8()  + (((uint16_t) this->raw8()) <<  8);}
					uint32_t raw32() {return raw16() + (((uint32_t)raw16()) << 16);}
					uint64_t raw64() {return raw32() + (((uint64_t)raw32()) << 32);}
				};
				template<class base_rng> class ADAPT_OUTPUT_1_TO_ALL<16, base_rng> : public base_rng {
				public:
					static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_ALL;
					using base_rng_type = base_rng;
					uint8_t  raw8()  {return (uint8_t)this->raw16();}
					uint32_t raw32() {return this->raw16() + (((uint32_t)this->raw16()) << 16);}
					uint64_t raw64() {return raw32() + (((uint64_t)raw32()) << 32);}
				};
				template<class base_rng> class ADAPT_OUTPUT_1_TO_ALL<32, base_rng> : public base_rng{
				public:
					static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_ALL;
					using base_rng_type = base_rng;
					uint8_t  raw8()  {return (uint8_t)this->raw32();}
					uint16_t raw16() {return (uint16_t)this->raw32();}
					uint64_t raw64() {return this->raw32() + (((uint64_t)this->raw32()) << 32);}
				};
				template<class base_rng> class ADAPT_OUTPUT_1_TO_ALL<64, base_rng> : public base_rng{
				public:
					static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_ALL;
					using base_rng_type = base_rng;
					uint8_t  raw8()  {return (uint8_t)this->raw64();}
					uint16_t raw16() {return (uint16_t)this->raw64();}
					uint32_t raw32() {return (uint32_t)this->raw64();}
				};

				template<int output_bits, class base_rng> class NORMALIZE_OUTPUT<OUTPUT_TYPES::NORMAL_1, output_bits, base_rng> {
					public:using t = ADAPT_OUTPUT_1_TO_ALL<output_bits, base_rng>;
				};
				template<int output_bits, class base_rng> class NORMALIZE_OUTPUT<OUTPUT_TYPES::NORMAL_ALL, output_bits, base_rng> {
					public:using t = base_rng;
				};

				template<class base_rng> class ADD_DISTRIBUTIONS : public base_rng {
				public:
//						static constexpr int DISTRIBUTIONS_TYPE = DISTRIBUTIONS_TYPE__NORMAL;
					uint32_t rand_i32 ( uint32_t max ) {
						uint32_t mask, tmp;
						max -= 1;
						mask = max;
						mask |= mask >> 1; mask |= mask >>  2; mask |= mask >> 4;
						mask |= mask >> 8; mask |= mask >> 16;
						while (1) {
							tmp = this->raw32() & mask;
							if (tmp <= max) return tmp;
						}
					}

					uint64_t rand_i64 ( uint64_t max ) {
						uint64_t mask, tmp;
						max -= 1;
						mask = max;
						mask |= mask >> 1; mask |= mask >>  2; mask |= mask >>  4;
						mask |= mask >> 8; mask |= mask >> 16; mask |= mask >> 32;
						while (1) {
							tmp = this->raw64() & mask;
							if (tmp <= max) return tmp;
						}
					}
					uint32_t rand_i32_fast ( uint32_t max ) {return randi32_fast_implementation(this->raw32(), max);}

					//random floating point numbers:
					float rand_float() { return rand_float_implementation(this->raw32()); }
					float rand_float( float m ) { return rand_float() * m; }
					double rand_double() { return rand_double_implementation(this->raw64()); }
					double rand_double ( double m ) { return rand_double() * m; }

					//Boost / C++0x TR1 compatibility:
#if defined PRACTRAND_BOOST_COMPATIBILITY
					typedef uint64_t result_type;
					result_type operator()() {return this->raw64();}
					static const bool has_fixed_value = true;
					static const result_type min_value = 0;
					static const result_type max_value = ~(result_type)0;
					result_type min() const {return min_value;}
					result_type max() const {return max_value;}
#endif
				};

				template<class base_rng> class NORMALIZE_ALL {
				public:
					using t = ADAPT_SEEDING< (base_rng::FLAGS & PractRand::RNGs::FLAG::NEEDS_GENERIC_SEEDING),
						ADD_DISTRIBUTIONS<
							typename NORMALIZE_OUTPUT<base_rng::OUTPUT_TYPE, base_rng::OUTPUT_BITS, base_rng>::t
						>
					>;
				};

//*/
			}//namespace _Internal


			template<class base_rng> class RAW_TO_LIGHT_WEIGHT_RNG : public _Internal::NORMALIZE_ALL<base_rng>::t {
			public:
				RAW_TO_LIGHT_WEIGHT_RNG(SEED_AUTO_TYPE) { this->autoseed(); }
				RAW_TO_LIGHT_WEIGHT_RNG(SEED_NONE_TYPE) {}
				RAW_TO_LIGHT_WEIGHT_RNG(uint64_t seed_low, uint64_t seed_high=0) {this->seed(seed_low, seed_high);}
				RAW_TO_LIGHT_WEIGHT_RNG(vRNG* seeder) {this->seed(seeder);}
			};
			//to do:
			//template<class base_rng> class RAW_TO_POLYMORPHIC_RNG;
			//template<class base_rng> class NORMAL_TO_POLYMORPHIC_RNG;
		}//namespace Adaptors
	}//namespace RNGs
}//namespace PractRand
#endif
