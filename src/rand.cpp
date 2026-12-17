#include <ctime>
#include <cstdio>
#include <print>
#include <string>
#include <vector>
#include <cmath>
#include <cstring>
#include <iostream>
#include <sstream>
#include <cstdlib>

#include <cstdint>
#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"

//for use in seeding & self-tests:
#include "PractRand/RNGs/all.h"

#ifdef PRACTRAND_FULL
#include <map>
#include "PractRand/test_helpers.h"
#endif

namespace PractRand {
	const char* version_str = "0.96";
	SEED_AUTO_TYPE SEED_AUTO;
	SEED_NONE_TYPE SEED_NONE;
	void (*error_callback)(const char* ) = NULL;
	void issue_error ( const char* msg) {
		if (error_callback) error_callback(msg);
		else {
			if (msg) std::println(stderr, "{}", msg);
			std::println(stderr, "an error occurred, aborting");
			std::exit(1);
		}
	}
	void hook_error_handler(void (*callback)(const char* msg)) {
		error_callback = callback;
	}
	class SerializingStateWalker : public StateWalkingObject {
	public:
		char* buffer;
		std::size_t max_size;
		std::size_t size_used;
		SerializingStateWalker( char* buffer_, std::size_t max_size_ )
			: buffer(buffer_), max_size(max_size_), size_used(0)
		{}
		void push(uint8_t value) {
			std::size_t index = size_used++;
			if (index < max_size) buffer[index] = value;
		}
		void handle(bool&   v) override {push(v ? 1 : 0);}
		void handle(uint8_t&  v) override {push(v);}
		void handle(uint16_t& v) override {uint8_t  tmp=uint8_t (v); handle(tmp); tmp=uint8_t (v>> 8); handle(tmp);}
		void handle(uint32_t& v) override {uint16_t tmp=uint16_t(v); handle(tmp); tmp=uint16_t(v>>16); handle(tmp);}
		void handle(uint64_t& v) override {uint32_t tmp=uint32_t(v); handle(tmp); tmp=uint32_t(v>>32); handle(tmp);}
		void handle(float&  v) override {
			//uses excess bits to hopefully safely handle floats that might not be exactly IEEE
			bool sign = v < 0;
			v = std::fabs(v);
			int exp;
			double n = std::frexp(v, &exp);
			uint16_t tmp_exp = uint16_t( (exp<<1) + (sign?1:0));
			handle(tmp_exp);
			uint32_t tmp_sig = uint32_t(std::ldexp(n - 0.5, 32));
			handle(tmp_sig);
		}
		void handle(double& v) override {
			//uses excess bits to hopefully safely handle floats that might not be exactly IEEE
			bool sign = v < 0;
			v = std::fabs(v);
			int exp;
			double n = std::frexp(v, &exp);
			uint32_t tmp_exp = uint32_t(exp + (sign?0x80000000:0));
			handle(tmp_exp);
			uint64_t tmp_sig = uint64_t(std::ldexp(n - 0.5, 64));
			handle(tmp_sig);
		}
		[[nodiscard]] uint32_t get_properties() const override {return FLAG_READ_ONLY;}
	};
	class DeserializingStateWalker : public StateWalkingObject {
	public:
		const char* buffer;
		std::size_t max_size;
		std::size_t size_used;
		DeserializingStateWalker( const char* buffer_, std::size_t max_size_ )
			: buffer(buffer_), max_size(max_size_), size_used(0)
		{}
		uint8_t pop8() {
			std::size_t index = size_used++;
			if (index < max_size) return buffer[index];
			else return 0;
		}
		uint16_t pop16() {uint16_t tmp=pop8 (); tmp|=uint16_t(pop8 ())<< 8; return tmp;}
		uint32_t pop32() {uint32_t tmp=pop16(); tmp|=uint32_t(pop16())<<16; return tmp;}
		uint64_t pop64() {uint64_t tmp=pop32(); tmp|=uint64_t(pop32())<<32; return tmp;}
		void handle(bool&   v) override {v = pop8() ? true : false;}
		void handle(uint8_t&  v) override {v = pop8();}
		void handle(uint16_t& v) override {v = pop16();}
		void handle(uint32_t& v) override {v = pop32();}
		void handle(uint64_t& v) override {v = pop64();}
		void handle(float&  v) override {
			uint16_t tmp_exp = pop16();
			uint32_t tmp_sig = pop32();
			bool sign = (tmp_exp & 1) ? true : false;
			int exp = int(tmp_exp >> 1);
			if (exp >= 0x4000) exp -= 0x8000;
			v = (sign ? -1.0f : 1.0f) * float(std::ldexp((double)tmp_sig, exp-32));
		}
		void handle(double& v) override {
			uint16_t tmp_exp = pop16();
			uint64_t tmp_sig = pop64();
			bool sign = (tmp_exp & 1) ? true : false;
			int exp = int(tmp_exp >> 1);
			if (exp >= 0x4000) exp -= 0x8000;
			v = (sign ? -1.0 : 1.0) * std::ldexp((double)tmp_sig, exp-64);
		}
		[[nodiscard]] uint32_t get_properties() const override {return 0;}
	};
	class PrintingStateWalker : public StateWalkingObject {
		std::ostringstream outbuf;
		bool first;
		void pre() {
			if (first) first = false;
			else outbuf << ",";
		}
	public:
		PrintingStateWalker() : first(true) {}
		void handle(bool&   v) override { pre(); outbuf << v; }
		void handle(uint8_t&  v) override { pre(); outbuf << static_cast<unsigned int>(v); }
		void handle(uint16_t& v) override { pre(); outbuf << v; }
		void handle(uint32_t& v) override { pre(); outbuf << v; }
		void handle(uint64_t& v) override { pre(); outbuf << v; }
		void handle(float&  v) override { pre(); outbuf << v; }
		void handle(double& v) override { pre(); outbuf << v; }

		uint32_t get_properties() const override { return FLAG_CLUMSY; }
		std::string get_string() const { return outbuf.str(); }
		void reset() { first = true; outbuf.str(""); }
	};
	class GenericIntegerSeedingStateWalker : public StateWalkingObject {
	public:
		PractRand::RNGs::Raw::arbee seeder;
		GenericIntegerSeedingStateWalker(uint64_t seed1, uint64_t seed2) : seeder(seed1, seed2) {}
		void handle(bool&   v) override {v = (seeder.raw8() & 1) ? true : false;}
		void handle(uint8_t&  v) override {v = seeder.raw8 ();}
		void handle(uint16_t& v) override {v = seeder.raw16();}
		void handle(uint32_t& v) override {v = seeder.raw32();}
		void handle(uint64_t& v) override {v = seeder.raw64();}
		void handle(float&) override {issue_error("RNGs with default integer seeding should not contain floating point values");}
		void handle(double& ) override {issue_error("RNGs with default integer seeding should not contain floating point values");}
		[[nodiscard]] uint32_t get_properties() const override { return FLAG_CLUMSY | FLAG_SEEDER; }
	};
	/*class GenericSeedingStateWalker : public StateWalkingObject {
	public:
		PractRand::RNGs::vRNG *seeder;
		GenericSeedingStateWalker(RNGs::vRNG *seeder_) : seeder(seeder_) {}
		virtual void handle(bool   &v) { v = (seeder->raw8() & 1) ? true : false; }
		virtual void handle(uint8_t  &v) {v = seeder->raw8 ();}
		virtual void handle(uint16_t &v) {v = seeder->raw16();}
		virtual void handle(uint32_t &v) {v = seeder->raw32();}
		virtual void handle(uint64_t &v) {v = seeder->raw64();}
		virtual void handle(float  &) {issue_error("RNGs with default seeding should not contain floating point values");}
		virtual void handle(double &) {issue_error("RNGs with default seeding should not contain floating point values");}
		virtual uint32_t get_properties() const {return FLAG_CLUMSY | FLAG_SEEDER;}
	};*/
	namespace AutoSeeder {
		constexpr int POOL_SIZE = 5;
		static bool initialized = false;
		static bool enough_entropy_found;
		static uint64_t shared_entropy[POOL_SIZE] = {0};
		static void initialize() {// NOT thread-safe
			if (initialized) return;
			initialized = true;
			PractRand::RNGs::Polymorphic::sha2_based_pool entropy_pool;
			//PractRand::RNGs::Polymorphic::arbee entropy_pool;
			enough_entropy_found = entropy_pool.add_entropy_automatically(1);
			for (int i = 0; i < POOL_SIZE; i++) shared_entropy[i] = entropy_pool.raw64();
		}
		static void get_autoseed_fixed_entropy(uint64_t entropy[5], const void* target) {
			// NOT thread-safe the first time it's run
			if (!initialized) initialize();
			static thread_local uint64_t intrathread_count = 0;
			static thread_local uint64_t thread_identifier = 0;
			if (!intrathread_count) thread_identifier = PractRand::Internals::issue_unique_identifier();
			++intrathread_count;
			entropy[0] = shared_entropy[0] ^ intrathread_count;
			entropy[1] = shared_entropy[1] ^ thread_identifier;
			entropy[2] = shared_entropy[2];
			entropy[3] = shared_entropy[3];
			entropy[4] = shared_entropy[4];
#if 0
			//I think the combination of an address and a non-zero time span guarantees uniqueness on a per-run basis
			//but it requires blocking on the time span
			std::clock_t start_clock = std::clock();
			std::time_t start_time = std::time(NULL);
			std::clock_t end_clock;
			std::time_t end_time;
			while (true) {
				end_clock = std::clock();
				end_time = std::time(NULL);
				if (start_clock != end_clock) break;
				if (start_time  != end_time) break;
			}
			uint64_t target_addr = (uint64_t)target;
			//bool which_time = (end_clock == start_clock);
			//uint64_t timestamp = which_time ? end_time : end_clock;
			entropy[0] = shared_entropy[0] ^ target_addr;
			entropy[1] = shared_entropy[1] ^ end_time;
			entropy[2] = shared_entropy[2] ^ end_clock;
			entropy[3] = shared_entropy[3];
			entropy[4] = shared_entropy[4];
#endif
		}
		class AutoSeedingStateWalker : public StateWalkingObject {
		public:
			PractRand::RNGs::Polymorphic::arbee seeder;
			AutoSeedingStateWalker(const void* target) {
				//get_autoseed_entropy(&seeder, target);
				uint32_t seed_and_iv[10];
				get_autoseed_fixed_entropy((uint64_t*)&seed_and_iv[0], &seeder);

				PractRand::RNGs::Polymorphic::chacha bootstrap(seed_and_iv, 10, false);

				std::memset(seed_and_iv, 0, sizeof(seed_and_iv));
				seeder.seed(&bootstrap);
			}
			void handle(bool&   v) override {v = (seeder.raw8() & 1) ? true : false;}
			void handle(uint8_t&  v) override {v = seeder.raw8 ();}
			void handle(uint16_t& v) override {v = seeder.raw16();}
			void handle(uint32_t& v) override {v = seeder.raw32();}
			void handle(uint64_t& v) override {v = seeder.raw64();}
			void handle(float&  v) override {issue_error("RNGs with auto-seeding should not contain floating point values");}
			void handle(double& v) override {issue_error("RNGs with auto-seeding should not contain floating point values");}
			[[nodiscard]] uint32_t get_properties() const override {return FLAG_CLUMSY | FLAG_SEEDER;}
		};
		class CryptoAutoSeedingStateWalker : public StateWalkingObject {
		public:
			//PractRand::RNGs::Polymorphic::sha2_based_pool seeder;
			PractRand::RNGs::Polymorphic::trivium seeder;
			CryptoAutoSeedingStateWalker(void* ptr1) : seeder(PractRand::SEED_NONE) {
				PractRand::RNGs::Polymorphic::sha2_based_pool entropy_pool;
				if (!entropy_pool.add_entropy_automatically())
					issue_error("PractRand: failed to obtain entropy for cryptographic quality autoseeding");
				uint64_t extra[5];
				get_autoseed_fixed_entropy(extra, ptr1);
				for (int i = 0; i < 5; i++) entropy_pool.add_entropy64(extra[i]);
				std::memset(extra, 0, sizeof(extra));
				if (false) {
					seeder.seed(&entropy_pool);//probably stronger, but... not 100% sure with Trivium
				}
				else {
					//what we're supposed to do:
					constexpr int B = 20;
					uint8_t s[B];
					for (int i = 0; i < B; i++) s[i] = entropy_pool.raw8();
					seeder.seed(s, B);
					std::memset(s, 0, B);
					for (int i = 0; i < 4; i++) seeder.raw64();//strength of Trivium might be improved by skipping a few outputs after seeding
				}
			}
			void handle(bool&   v) override {v = (seeder.raw8() & 1) ? true : false;}
			void handle(uint8_t&  v) override {v = seeder.raw8 ();}
			void handle(uint16_t& v) override {v = seeder.raw16();}
			void handle(uint32_t& v) override {v = seeder.raw32();}
			void handle(uint64_t& v) override {v = seeder.raw64();}
			void handle(float&) override {issue_error("RNGs with auto-seeding should not contain floating point values");}
			void handle(double& ) override {issue_error("RNGs with auto-seeding should not contain floating point values");}
			[[nodiscard]] uint32_t get_properties() const override {return FLAG_CLUMSY | FLAG_SEEDER;}
		};
	}
	namespace Internals {
		uint32_t rand_i32_fast_implementation(uint32_t random_value, uint32_t max) {
			return uint32_t((uint64_t(max) * random_value) >> 32);
		}
		StateWalkingObject* int_to_rng_seeder(uint64_t seed_low, uint64_t seed_high) {
			return new GenericIntegerSeedingStateWalker(seed_low, seed_high);
		}
		StateWalkingObject* vrng_to_rng_seeder(RNGs::vRNG* rng) {
			uint64_t seed_low, seed_high; seed_low = rng->raw64(); seed_high = rng->raw64();// have to make sure they're generated in order
			return new GenericIntegerSeedingStateWalker(seed_low, seed_high);
		}
		StateWalkingObject* get_autoseeder(const void* target) {
			return new AutoSeeder::AutoSeedingStateWalker(target);
		}
		float rand_float_implementation(uint32_t raw) {
			return  float((raw & ((uint32_t(1) << 24) - 1)) *  float(1.0 / 16777216.0));
		}
		double rand_double_implementation(uint64_t raw) {
			return double(raw >> 11) * double(1.0 / 9007199254740992.0);
			/*
				Pros:
					Fast.  Simple.  Reasonable.
				Cons:
					the mean is NOT 0.5, but instead 0.49999999999999994448884876874217
						pretty much all possible solutions make the output range [0.0-1.0] instead of [0.0-1.0)
						which doesn't sound that bad really?
						many solutions are also slower
					not all values can be produced - all in [0.5,1.0) are produced, but between [0.0,0.5) many are ommitted
						solutions are significantly slower?
					if multiplication is slow, then the multiplication can be slower than add-reinterpret-subtract alternative
			*/
		}
		void test_random_access(PractRand::RNGs::vRNG* rng, PractRand::RNGs::vRNG* known_good, uint64_t period_low64=0, uint64_t period_high64=0) {
			uint64_t seed = known_good->raw64();
			uint8_t a1, a2, a3, b1, b2, b3;
			//basic check
			rng->seed(seed);
			a1 = rng->raw8(); a2 = rng->raw8(); a3 = rng->raw8();
			a1 = rng->raw8(); a2 = rng->raw8(); a3 = rng->raw8();
			rng->seed(seed);
			rng->seek_forward(3);
			b1 = rng->raw8(); b2 = rng->raw8(); b3 = rng->raw8();
			if (a1 != b1 || a2 != b2 || a3 != b3) PractRand::issue_error("PractRand::test_random_access failed (1)");
			//check a longer range seek
			seed = known_good->raw64();
			rng->seed(seed);
			int how_far = known_good->rand_i32(13179);
			for (int i = 0; i < how_far; i++) rng->raw8();
			a1 = rng->raw8(); a2 = rng->raw8(); a3 = rng->raw8();
			rng->seed(seed);
			rng->seek_forward(how_far);
			b1 = rng->raw8(); b2 = rng->raw8(); b3 = rng->raw8();
			if (a1 != b1 || a2 != b2 || a3 != b3) PractRand::issue_error("PractRand::test_random_access failed (2)");
			//check a more exotic pattern of seeks, with some longer still seeks
			for (int i = 0; i < 10; i++) {
				seed = known_good->raw64();
				rng->seed(seed);
				int64_t how_far = known_good->raw64();
				while (how_far == 0x8000000000000000ull) how_far = known_good->raw64();//we can't negate this value, so the code would fail
				if (how_far > 0) rng->seek_forward(how_far);
				else if (how_far < 0) rng->seek_backward(-how_far);
				a1 = rng->raw8(); a2 = rng->raw8(); a3 = rng->raw8();
				int64_t delta = how_far;
				rng->seed(seed);
				while (delta) {
					if (delta > 0) {
						uint64_t adjust = known_good->rand_i64(delta + 1);
						rng->seek_forward(adjust);
						delta -= adjust;
					}
					else {
						uint64_t adjust = known_good->rand_i64(1 - delta);
						rng->seek_backward(adjust);
						delta += adjust;
					}
				}
				b1 = rng->raw8(); b2 = rng->raw8(); b3 = rng->raw8();
				if (a1 != b1 || a2 != b2 || a3 != b3) PractRand::issue_error("PractRand::test_random_access failed (3)");
			}
			//check cycle length if one was reported
			//could add a check on prime factorization of cycle lengths, but that would be more trouble than it's worth right now
			if (period_low64 || period_high64) {
				rng->seed(seed);
				a1 = rng->raw8(); a2 = rng->raw8(); a3 = rng->raw8();
				rng->seed(seed);
				rng->seek_forward(period_low64, period_high64);
				b1 = rng->raw8(); b2 = rng->raw8(); b3 = rng->raw8();
				if (a1 != b1 || a2 != b2 || a3 != b3) PractRand::issue_error("PractRand::test_random_access failed (4)");
				rng->seed(seed);
				rng->seek_backward(period_low64, period_high64);
				b1 = rng->raw8(); b2 = rng->raw8(); b3 = rng->raw8();
				if (a1 != b1 || a2 != b2 || a3 != b3) PractRand::issue_error("PractRand::test_random_access failed (5)");
			}
		}
	}
	namespace RNGs {
		vRNG::~vRNG() {}
		void vRNG::get_maximum_seed(uint64_t& seed_low, uint64_t& seed_high) const {
			seed_low = 0;
			seed_high = 0;
		}
		long vRNG::serialize( char* buffer, long buffer_size ) {//returns serialized size, or zero on failure
			SerializingStateWalker serializer(buffer, buffer_size);
			walk_state(&serializer);
			if (serializer.size_used <= (std::size_t)buffer_size) return serializer.size_used;
			return 0;
		}
		char* vRNG::serialize( std::size_t* size_ ) {//returns malloced block, or NULL on error, sets *size to size of block
			SerializingStateWalker byte_counter(NULL, 0);
			walk_state(&byte_counter);
			std::size_t size = byte_counter.size_used;
			*size_ = size;
			if (!size) return NULL;
			char* buffer = (char*)std::malloc(size);
			if (!buffer) return NULL;
			SerializingStateWalker serializer(buffer, size);
			walk_state(&serializer);
			if (serializer.size_used != size) {
				std::free(buffer);
				return NULL;
			}
			return buffer;
		}
		std::string vRNG::print_state() {
			PrintingStateWalker printer;
			walk_state(&printer);
			return printer.get_string();
		}
		bool vRNG::deserialize( const char* buffer, long size ) {//returns number of bytes used, or zero on error
			DeserializingStateWalker deserializer(buffer, size);
			walk_state(&deserializer);
			return deserializer.size_used == size;
		}
		void vRNG::seed(uint64_t i1, uint64_t i2) {
			GenericIntegerSeedingStateWalker walker(i1, i2);
			walk_state(&walker);
			flush_buffers();
		}
		void vRNG::seed_fast(uint64_t i) {
			seed(i, 0);
		}
		void vRNG::seed(vRNG* rng) {
			uint64_t s1 = rng->raw64();
			uint64_t s2 = rng->raw64();
			seed(s1, s2);
		}
		void vRNG::autoseed() {
			AutoSeeder::AutoSeedingStateWalker walker(this);
			walk_state(&walker);
			flush_buffers();
		}
		uint32_t vRNG::rand_i32(uint32_t max) {
			PRACTRAND__RANDI32_IMPLEMENTATION(max)
		}
		uint64_t vRNG::rand_i64(uint64_t max) {
			PRACTRAND__RANDI64_IMPLEMENTATION(max)
		}
		uint32_t vRNG::rand_i32_fast(uint32_t max) {
			return Internals::rand_i32_fast_implementation(raw32(), max);
		}
		float vRNG::rand_float() { return Internals::rand_float_implementation(raw32()); }
		double vRNG::rand_double() { return Internals::rand_double_implementation(raw64()); }
		double vRNG::gaussian() {
			uint64_t a = raw64();
			uint64_t b = raw64();
			return Internals::generate_gaussian_popcount_lookup_quadratic(a, b);
		}
		uint64_t vRNG::get_flags() const {return 0;}
		void vRNG::seek_forward (uint64_t, uint64_t) {}
		void vRNG::seek_backward(uint64_t, uint64_t) {}
		void vRNG::flush_buffers() {}


		int vRNG8::get_native_output_size() const {return 8;}
		uint16_t vRNG8::raw16() {
			uint16_t r = raw8();
			return r | (uint16_t(raw8())<<8);
		}
		uint32_t vRNG8::raw32() {
			uint32_t r = raw8();
			r = r | (uint32_t(raw8()) << 8);
			r = r | (uint32_t(raw8()) << 16);
			return r | (uint32_t(raw8()) << 24);
		}
		uint64_t vRNG8::raw64() {
			uint64_t r = raw8();
			r = r | (uint64_t(raw8()) << 8);
			r = r | (uint64_t(raw8()) << 16);
			r = r | (uint64_t(raw8()) << 24);
			r = r | (uint64_t(raw8()) << 32);
			r = r | (uint64_t(raw8()) << 40);
			r = r | (uint64_t(raw8()) << 48);
			return r | (uint64_t(raw8()) << 56);
		}

		int vRNG16::get_native_output_size() const {return 16;}
		uint8_t  vRNG16::raw8()  {return uint8_t(raw16());}
		uint32_t vRNG16::raw32() {
			uint32_t r = raw16();
			return r | (uint32_t(raw16()) << 16);
		}
		uint64_t vRNG16::raw64() {
			uint64_t r = raw16();
			r = r | (uint64_t(raw16()) << 16);
			r = r | (uint64_t(raw16()) << 32);
			return r | (uint64_t(raw16()) << 48);
		}

		int vRNG32::get_native_output_size() const {return 32;}
		uint8_t  vRNG32::raw8()  {return uint8_t (raw32());}
		uint16_t vRNG32::raw16() {return uint16_t(raw32());}
		uint64_t vRNG32::raw64() {
			uint32_t r = raw32();
			return r | (uint64_t(raw32()) << 32);
		}

		int vRNG64::get_native_output_size() const {return 64;}
		uint8_t  vRNG64::raw8()  {return uint8_t (raw64());}
		uint16_t vRNG64::raw16() {return uint16_t(raw64());}
		uint32_t vRNG64::raw32() {return uint32_t(raw64());}

		void vRNG::reset_entropy()       {}
		void vRNG::add_entropy8 (uint8_t)  {}
		void vRNG::add_entropy16(uint16_t) {}
		void vRNG::add_entropy32(uint32_t) {}
		void vRNG::add_entropy64(uint64_t) {}
		void vRNG::add_entropy_N(const void* _data, std::size_t length) {
			const uint8_t* data = (const uint8_t*)_data;
			for (unsigned long i = 0; i < length; i++) add_entropy8(data[i]);
		}
		bool vRNG::add_entropy_automatically(int milliseconds) {
			return PractRand::Internals::add_entropy_automatically(this, milliseconds);
		}

		void vRNG8::add_entropy16(uint16_t value) { add_entropy8(uint8_t(value >> 0)); add_entropy8(uint8_t(value >> 8)); }
		void vRNG8::add_entropy32(uint32_t value) { add_entropy8(uint8_t(value >> 0)); add_entropy8(uint8_t(value >> 8)); add_entropy8(uint8_t(value >> 16)); add_entropy8(uint8_t(value >> 24)); }
		void vRNG8::add_entropy64(uint64_t value) {
			add_entropy8(uint8_t(value >> 0)); add_entropy8(uint8_t(value >> 8)); add_entropy8(uint8_t(value >> 16)); add_entropy8(uint8_t(value >> 24));
			add_entropy8(uint8_t(value >> 32)); add_entropy8(uint8_t(value >> 40)); add_entropy8(uint8_t(value >> 48)); add_entropy8(uint8_t(value >> 56));
		}

		void vRNG16::add_entropy8 (uint8_t  value) { add_entropy16(value); }
		void vRNG16::add_entropy32(uint32_t value) { add_entropy16(uint16_t(value >> 0)); add_entropy16(uint16_t(value >> 16)); }
		void vRNG16::add_entropy64(uint64_t value) { add_entropy16(uint16_t(value >> 0)); add_entropy16(uint16_t(value >> 16)); add_entropy16(uint16_t(value >> 32)); add_entropy16(uint16_t(value >> 48)); }

		void vRNG32::add_entropy8 (uint8_t  value) { add_entropy32(value); }
		void vRNG32::add_entropy16(uint16_t value) { add_entropy32(value); }
		void vRNG32::add_entropy64(uint64_t value) { add_entropy32(uint32_t(value >> 0)); add_entropy32(uint32_t(value >> 32)); }

		void vRNG64::add_entropy8 (uint8_t  value) { add_entropy64(value); }
		void vRNG64::add_entropy16(uint16_t value) { add_entropy64(value); }
		void vRNG64::add_entropy32(uint32_t value) { add_entropy64(value); }
	}
	void self_test_PractRand() {
		//for these algorithms, I test against published test-vectors
		RNGs::Raw::hc256::self_test();
		RNGs::Raw::isaac32x256::self_test();
		RNGs::Raw::trivium::self_test();
		RNGs::Raw::chacha::self_test();
		RNGs::Raw::salsa::self_test();
		//RNGs::Raw::NotRecommended::mt19937::self_test();

		//for these algorithms, I can't find any published test vectors, so I test against my own output
		RNGs::Raw::jsf32::self_test();
		RNGs::Raw::jsf64::self_test();

		//for these algorithms, I don't yet have any tests at all:
		//RNGs::Raw::isaac64x256::self_test();
		//RNGs::Raw::sfc16::self_test();
		//RNGs::Raw::sfc32::self_test();
		//RNGs::Raw::sfc64::self_test();

		RNGs::Polymorphic::hc256 known_good(PractRand::SEED_AUTO);

		//random access checks
		{RNGs::Polymorphic::chacha rng(PractRand::SEED_NONE); PractRand::Internals::test_random_access(&rng, &known_good, 0, 1ull << 36); }
		{ RNGs::Polymorphic::salsa rng(PractRand::SEED_NONE); PractRand::Internals::test_random_access(&rng, &known_good, 0, 1ull << 36); }
		//uint64_t x = SEED_NONE;
		//{RNGs::Polymorphic::xsm32 rng(PractRand::SEED_NONE); PractRand::Internals::test_random_access(&rng, &known_good, 0, 1); }
		//{RNGs::Polymorphic::xsm64 rng(PractRand::SEED_NONE); PractRand::Internals::test_random_access(&rng, &known_good, 0, 0); }
		//{RNGs::Polymorphic::rarns16 rng(PractRand::SEED_NONE); PractRand::Internals::test_random_access(&rng, &known_good, (1ull << 48) - 1, 0); }
		//{RNGs::Polymorphic::rarns32 rng(PractRand::SEED_NONE); PractRand::Internals::test_random_access(&rng, &known_good, 0xFfFfFfFfFfFfFfFfull, (1ull << 32) - 1); }
		//{RNGs::Polymorphic::rarns64 rng(PractRand::SEED_NONE); PractRand::Internals::test_random_access(&rng, &known_good); }

		//in the full version, also test some things used by the tests themselves
#ifdef PRACTRAND_FULL
		// ilog2/count_low_bits/count_high_bits have different implementations for different ISAs and different compilers
		// which makes it easy for bugs to slip by
		// so some validation is needed
		// of course, this is simply more opportunity for bugs... but hopefully this will notice if *changes* in behavior occur, when switching ISAs or compilers or something
		using namespace PractRand::Internals;
		for (long x = 0; x < 64 + 1; x++) {
			uint32_t word32;
			uint64_t word64;
			if (x < 32) word32 = uint32_t(1) << x; else word32 = 0;
			if (x < 64) word64 = uint64_t(1) << x; else word64 = 0;
			long i;
			i = ilog2_32(word32);
			if (!word32 && i != -1) issue_error("self_test failure (ilog2_32 1)");
			if (word32 && i != x) issue_error("self_test failure (ilog2_32 2)");
			i = ilog2_64(word64);
			if (!word64 && i != -1) issue_error("self_test failure (ilog2_64 1)");
			if (word64 && i != x) issue_error("self_test failure (ilog2_64 2)");
			//i = count_low_zeroes32(word32);
			//if (word32 && i != x) issue_error("self_test failure (count_low_zeroes32 1)");
			//if (!word32 && i != 32) issue_error("self_test failure (count_low_zeroes32 2)");
			//i = count_low_zeroes64(word64);
			//if (word64 && i != x) issue_error("self_test failure (count_low_zeroes64 1)");
			//if (!word64 && i != 64) issue_error("self_test failure (count_low_zeroes64 2)");
			//i = count_high_zeroes32(word32);
			//if (word32 && i != 31 - x) issue_error("self_test failure (count_high_zeroes32 1)");
			//if (!word32 && i != 32) issue_error("self_test failure (count_high_zeroes32 2)");
			//i = count_high_zeroes64(word64);
			//if (word64 && i != 63 - x) issue_error("self_test failure (count_high_zeroes64 1)");
			//if (!word64 && i != 64) issue_error("self_test failure (count_high_zeroes64 1)");
			//i = count_ones32(word32 - 1);
			//if (word32 && i != x) issue_error("self_test failure (count_ones32 1)");
			//if (!word32 && i != 32) issue_error("self_test failure (count_ones32 2)");
			//i = count_ones64(word64 - 1);
			//if (word64 && i != x) issue_error("self_test failure (count_ones64 1)");
			//if (!word64 && i != 64) issue_error("self_test failure (count_ones64 2)");
		}
		//if (count_ones32(0) != 0) issue_error("self_test failure (count_ones32 3)");
		if (ilog2_32(0xF0F0F0F0) != 31) issue_error("self_test failure (ilog2_32 3)");
		if (ilog2_32(0x0FF00FF0) != 27) issue_error("self_test failure (ilog2_32 4)");
		if (ilog2_32(0) != -1) issue_error("self_test failure (ilog2_32 5)");
		//if (count_low_zeroes32(0xF0F0F0F0ull) != 4) issue_error("self_test failure (count_low_zeroes32 3)");
		//if (count_high_zeroes32(0xF0F0F0F0ull) != 0) issue_error("self_test failure (count_high_zeroes32 3)");
		//if (count_low_zeroes32(0x0F0F0F0Full) != 0) issue_error("self_test failure (count_low_zeroes32 4)");
		//if (count_high_zeroes32(0x0F0F0F0Full) != 4) issue_error("self_test failure (count_high_zeroes32 4)");

		//if (count_ones64(0) != 0) issue_error("self_test failure (count_ones64 3)");
		if (ilog2_64(0xF0F0F0F0F0F0F0F0ull) != 63) issue_error("self_test failure (ilog2_64 3)");
		if (ilog2_64(0x0FF00FF00FF00FF0ull) != 59) issue_error("self_test failure (ilog2_64 4)");
		if (ilog2_64(0) != -1) issue_error("self_test failure (ilog2_64 5)");
		//if (count_low_zeroes64(0xF0F0F0F0F0F0F0F0ull) != 4) issue_error("self_test failure (count_low_zeroes64 3)");
		//if (count_high_zeroes64(0xF0F0F0F0F0F0F0F0ull) != 0) issue_error("self_test failure (count_high_zeroes64 3)");
		//if (count_low_zeroes64(0x0F0F0F0F0F0F0F0Full) != 0) issue_error("self_test failure (count_low_zeroes64 4)");
		//if (count_high_zeroes64(0x0F0F0F0F0F0F0F0Full) != 4) issue_error("self_test failure (count_high_zeroes64 4)");
#endif
	}
	bool initialize_PractRand() {
		if (!AutoSeeder::initialized)
			AutoSeeder::initialize();
#if 0
		union {
			uint64_t as64[1];
			uint32_t as32[2];
			uint16_t as16[4];
			uint8_t   as8[8];
		};
		as64[0] = 0x0123456789ABCDEFull;
		if (as8[7] != 0x01) {
			issue_error("PractRand - endianness configured incorrectly");
		}
#endif
		return AutoSeeder::enough_entropy_found;
	}
}
