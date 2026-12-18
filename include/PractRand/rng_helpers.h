#pragma once

#include "rng_basics.h"

#include <cstdint>

namespace PractRand {
	class StateWalkingObject {
	public:
		StateWalkingObject() = default;
		virtual ~StateWalkingObject() = default;
		StateWalkingObject(const StateWalkingObject&) = delete;
		StateWalkingObject& operator=(const StateWalkingObject&) = delete;
		StateWalkingObject(StateWalkingObject&&) = delete;
		StateWalkingObject& operator=(StateWalkingObject&&) = delete;
		virtual void handle(bool&) = 0;
		/*virtual void handle(unsigned char &) = 0;
		virtual void handle(unsigned short &) = 0;
		virtual void handle(unsigned int &) = 0;
		virtual void handle(unsigned long &) = 0;
		virtual void handle(unsigned long long &) = 0;*/
		virtual void handle(uint8_t&) = 0;
		virtual void handle(uint16_t&) = 0;
		virtual void handle(uint32_t&) = 0;
		virtual void handle(uint64_t&) = 0;

		virtual void handle(float&) = 0;
		virtual void handle(double&) = 0;

		//purposes:
		// 1. seeding
		// 2. serialization (serialize, deserialize, measure state size)
		// 3. avalanche style testing (measure state size / props, tweak bits in state, etc)
		// 4. ???
		static constexpr int FLAG_READ_ONLY = 1; // does not make changes
		static constexpr int FLAG_WRITE_ONLY = 2;// result does not depend upon prior state
		static constexpr int FLAG_CLUMSY = 4;    // may violate invariants (if also FLAG_READ_ONLY then only wants to see state visible to clumsy writers)
		static constexpr int FLAG_SEEDER = 8;    // some RNGs may have extra invariants enforced only on seeded states (minimum distance away from other seeded states on cycle)
		[[nodiscard]] virtual uint32_t get_properties() const = 0;
		[[nodiscard]] bool is_read_only() const { return (get_properties() & FLAG_READ_ONLY) != 0; }
		[[nodiscard]] bool is_write_only() const { return (get_properties() & FLAG_WRITE_ONLY) != 0; }
		[[nodiscard]] bool is_clumsy() const { return (get_properties() & FLAG_CLUMSY) != 0; }
		[[nodiscard]] bool is_seeder() const {return (get_properties() & FLAG_SEEDER) != 0;}

		/*void handle(signed char      &v) {handle((unsigned char)v);}
		void handle(signed short     &v) {handle((unsigned short)v);}
		void handle(signed int       &v) {handle((unsigned int)v);}
		void handle(signed long      &v) {handle((unsigned long)v);}
		void handle(signed long long &v) {handle((unsigned long long)v);}*/
		void handle(int8_t& v) {handle(reinterpret_cast<uint8_t&>(v));}
		void handle(int16_t&v) {handle(reinterpret_cast<uint16_t&>(v));}
		void handle(int32_t&v) {handle(reinterpret_cast<uint32_t&>(v));}
		void handle(int64_t&v) {handle(reinterpret_cast<uint64_t&>(v));}
#if defined __SIZEOF_INT128__
		void handle(uint128_t& v) {
			auto* ptr = reinterpret_cast<uint64_t*>(&v);
			handle(ptr[0]);
			handle(ptr[1]);
		}
		void handle(int128_t& v) {handle(reinterpret_cast<uint128_t&>(v));}
#endif

		StateWalkingObject& operator<<(uint8_t& v) {handle(v);return *this;}
		StateWalkingObject& operator<<(uint16_t&v) {handle(v);return *this;}
		StateWalkingObject& operator<<(uint32_t&v) {handle(v);return *this;}
		StateWalkingObject& operator<<(uint64_t&v) {handle(v);return *this;}
		StateWalkingObject& operator<<(int8_t& v) {handle(v);return *this;}
		StateWalkingObject& operator<<(int16_t&v) {handle(v);return *this;}
		StateWalkingObject& operator<<(int32_t&v) {handle(v);return *this;}
		StateWalkingObject& operator<<(int64_t&v) {handle(v);return *this;}
		StateWalkingObject& operator<<(float& v){handle(v);return *this;}
		StateWalkingObject& operator<<(double& v){handle(v);return *this;}
#if defined __SIZEOF_INT128__
		StateWalkingObject& operator<<(uint128_t& v) {handle(v);return *this;}
		StateWalkingObject& operator<<(int128_t& v) {handle(v);return *this;}
#endif
	};
	namespace RNGs {
		class vRNG;
	}
	StateWalkingObject* int_to_rng_seeder(uint64_t seed_low, uint64_t seed_high = 0);//must be deleted after use
	StateWalkingObject* vrng_to_rng_seeder(RNGs::vRNG*);//must be deleted after use
	//An autoseeding constructor passes its own unseeded object, which GCC's LTO then flags with
	//-Wmaybe-uninitialized.  The pointer is never read, and access(none) tells GCC so.
#if __has_cpp_attribute(gnu::access)
	[[gnu::access(none, 1)]]
#endif
	StateWalkingObject* get_autoseeder(const void*);//must be deleted after use
	namespace Internals {
		//rand.cpp
		uint32_t rand_i32_fast_implementation(uint32_t random_value, uint32_t max);//attempts to map 32 random bits to (approximately) uniform integers in the range [0, max) -- note that this is impossible to do perfectly, especially for large values of max
		float rand_float_implementation(uint32_t random_bits);//maps 32 random bits to a random ieee754 single-precision floating point number ; output is in the range [0,1)
		double rand_double_implementation(uint64_t random_bits);//maps 64 random bits to a random ieee754 double-precision floating point number ; output is in the range [0,1)
		//inline
		//non_uniform.cpp
		// I'm going to get rid of some of these after I have more time to test them out
		// each converts raw random bits to gaussian distribution
		double generate_gaussian_lookup3_linear(uint64_t raw64); // 277 M/sec on test computer
		double generate_gaussian_popcount_lookup_linear(uint64_t, uint64_t);// 248 M/sec on test computer
		double generate_gaussian_popcount_lookup_quadratic(uint64_t, uint64_t);// 233 M/sec on test computer
		double generate_gaussian_popcount_lookup_cubic(uint64_t, uint64_t);// 222 M/sec on test computer
		double generate_gaussian_popcount_sum(uint64_t, uint64_t);// 228 M/sec on test computer
		double generate_gaussian_popcount_sum2(uint64_t, uint64_t, uint64_t, uint64_t, uint64_t);// 114 M/sec on test computer
		double generate_gaussian_high_quality(uint64_t a, uint64_t b, uint64_t c);//
		bool _generate_gaussian_ziggurat(double& result, uint64_t, uint64_t);// ziggurat-based implementation needs slightly different interface
		template<typename RNG> double generate_with_ziggurat(RNG& rng) { // 173 M/sec on test computer
			while (true) {
				double rv = 0;  uint64_t a = rng.raw64(); uint64_t b = rng.raw64();
				if (PractRand::Internals::_generate_gaussian_ziggurat(rv, a, b)) return rv;
			}
		}
		//rand.cpp
		void test_random_access(PractRand::RNGs::vRNG* rng, PractRand::RNGs::vRNG* known_good, uint64_t period_low64, uint64_t period_high64);
		//platform_specific.cpp
		bool add_entropy_automatically( PractRand::RNGs::vRNG* entropy_pool, int milliseconds=0 );
		uint64_t issue_unique_identifier();
		uint64_t high_resolution_time();
		//math.cpp
		void fast_forward_lcg128 ( uint64_t how_far_low, uint64_t how_far_high, uint64_t& value_low, uint64_t& value_high, uint64_t mul_low, uint64_t mul_high, uint64_t add_low, uint64_t add_high );
		uint64_t fast_forward_lcg64 ( uint64_t how_far, uint64_t val, uint64_t mul, uint64_t add );
		uint32_t fast_forward_lcg32 ( uint32_t how_far, uint32_t val, uint32_t mul, uint32_t add );
		uint32_t fast_forward_lcg32c ( uint32_t how_far, uint32_t val, uint32_t mul, uint32_t add, uint32_t mod );
	}
}
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define PRACTRAND_POLYMORPHIC_RNG_BASICS_H(RNG) public:\
		static constexpr int OUTPUT_TYPE = OUTPUT_TYPES::NORMAL_ALL;\
		static constexpr int OUTPUT_BITS = Raw:: RNG ::OUTPUT_BITS;\
		static constexpr int FLAGS = Raw:: RNG ::FLAGS;\
		Raw:: RNG implementation{};\
		explicit RNG (uint64_t seed_low, uint64_t seed_high = 0) {seed(seed_low, seed_high);}\
		explicit RNG (vRNG* seeder) {seed(seeder);}\
		explicit RNG (SEED_AUTO_TYPE ) {autoseed();}\
		explicit RNG (SEED_NONE_TYPE ) {}\
		uint8_t  raw8 () override;\
		uint16_t raw16() override;\
		uint32_t raw32() override;\
		uint64_t raw64() override;\
		using vRNG::seed;\
		uint64_t get_flags() const override;\
		std::string get_name() const override;\
		void walk_state(StateWalkingObject* walker) override;
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define PRACTRAND_POLYMORPHIC_RNG_BASICS_C8(RNG) \
	uint8_t  PractRand::RNGs::Polymorphic:: RNG ::raw8 () {return implementation.raw8();}\
	uint16_t PractRand::RNGs::Polymorphic:: RNG ::raw16() {uint16_t r = implementation.raw8(); return (uint16_t(implementation.raw8()) << 8) | r;}\
	uint32_t PractRand::RNGs::Polymorphic:: RNG ::raw32() {\
		uint32_t r = implementation.raw8();\
		r = r | (uint32_t(implementation.raw8()) << 8);\
		r = r | (uint32_t(implementation.raw8()) << 16);\
		return r | (uint32_t(implementation.raw8()) << 24);\
	}\
	uint64_t PractRand::RNGs::Polymorphic:: RNG ::raw64() {\
		uint64_t r = raw32();\
		return r | (uint64_t(raw32()) << 32);\
	}\
	uint64_t PractRand::RNGs::Polymorphic:: RNG ::get_flags() const {return implementation.FLAGS;}\
	void PractRand::RNGs::Polymorphic:: RNG ::walk_state(StateWalkingObject* walker) {\
		implementation.walk_state(walker);\
	}
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define PRACTRAND_POLYMORPHIC_RNG_BASICS_C16(RNG) \
	uint8_t  PractRand::RNGs::Polymorphic:: RNG ::raw8 () {return uint8_t(implementation.raw16());}\
	uint16_t PractRand::RNGs::Polymorphic:: RNG ::raw16() {return implementation.raw16();}\
	uint32_t PractRand::RNGs::Polymorphic:: RNG ::raw32() {\
		uint16_t r = implementation.raw16();\
		return r | (uint32_t(implementation.raw16()) << 16);\
	}\
	uint64_t PractRand::RNGs::Polymorphic:: RNG ::raw64() {\
		uint64_t r = implementation.raw16();\
		r = r | (uint32_t(implementation.raw16()) << 16);\
		r = r | (uint64_t(implementation.raw16()) << 32);\
		return r | (uint64_t(implementation.raw16()) << 48);\
	}\
	uint64_t PractRand::RNGs::Polymorphic:: RNG ::get_flags() const {return implementation.FLAGS;}\
	void PractRand::RNGs::Polymorphic:: RNG ::walk_state(StateWalkingObject* walker) {\
		implementation.walk_state(walker);\
	}
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define PRACTRAND_POLYMORPHIC_RNG_BASICS_C32(RNG) \
	uint8_t  PractRand::RNGs::Polymorphic:: RNG ::raw8 () {return uint8_t (implementation.raw32());}\
	uint16_t PractRand::RNGs::Polymorphic:: RNG ::raw16() {return uint16_t(implementation.raw32());}\
	uint32_t PractRand::RNGs::Polymorphic:: RNG ::raw32() {return implementation.raw32();}\
	uint64_t PractRand::RNGs::Polymorphic:: RNG ::raw64() {\
		uint64_t r = implementation.raw32();\
		return (r << 32) | implementation.raw32();\
	}\
	uint64_t PractRand::RNGs::Polymorphic:: RNG ::get_flags() const {return implementation.FLAGS;}\
	void PractRand::RNGs::Polymorphic:: RNG ::walk_state(StateWalkingObject* walker) {\
		implementation.walk_state(walker);\
	}
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define PRACTRAND_POLYMORPHIC_RNG_BASICS_C64(RNG) \
	uint8_t  PractRand::RNGs::Polymorphic:: RNG ::raw8 () {return uint8_t (implementation.raw64());}\
	uint16_t PractRand::RNGs::Polymorphic:: RNG ::raw16() {return uint16_t(implementation.raw64());}\
	uint32_t PractRand::RNGs::Polymorphic:: RNG ::raw32() {return uint32_t(implementation.raw64());}\
	uint64_t PractRand::RNGs::Polymorphic:: RNG ::raw64() {return implementation.raw64();}\
	uint64_t PractRand::RNGs::Polymorphic:: RNG ::get_flags() const {return implementation.FLAGS;}\
	void PractRand::RNGs::Polymorphic:: RNG ::walk_state(StateWalkingObject* walker) {\
		implementation.walk_state(walker);\
	}

#if defined PRACTRAND_NO_LIGHT_WEIGHT_RNGS
#define PRACTRAND_LIGHT_WEIGHT_RNG(RNG)
#define PRACTRAND_LIGHT_WEIGHT_ENTROPY_POOL(RNG)
#else // ! PRACTRAND_NO_LIGHT_WEIGHT_RNGS
#include "rng_adaptors.h"
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define PRACTRAND_LIGHT_WEIGHT_RNG(RNG) 	\
	namespace LightWeight {\
		typedef PractRand::RNGs::Adaptors::RAW_TO_LIGHT_WEIGHT_RNG<PractRand::RNGs::Raw:: RNG > RNG;\
	}
#endif//PRACTRAND_PROVIDE_LIGHT_WEIGHT_RNGS
