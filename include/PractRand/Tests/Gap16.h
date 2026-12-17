#pragma once

#include "PractRand/test_helpers.h"
#include "PractRand/tests.h"

#include <cstdint>
#include <string>
#include <vector>

namespace PractRand::Tests {
		class Gap16 final : public TestBaseclass {
		public:
			void init( PractRand::RNGs::vRNG* known_good ) override;
			[[nodiscard]] std::string get_name() const override;// {return std::string("Gap16");}
			//virtual double get_result();
			//virtual double result_to_pvalue ( uint64_t blocks, double r );
			void get_results ( std::vector<TestResult>& results ) override;

			void test_blocks(TestBlock* data, int numblocks) override;
		protected:
			static constexpr int SIZE1 = 1<<9; //handles very short lags, tracks sets of (1 << SET1_SHIFT) gaps
			static constexpr int SIZE2 = 1<<14; //handles medium lags, tracks each set of (1 << SET2_SHIFT) gaps
			static constexpr int SIZE3 = 1<<14; //handles very long, very rare lags, tracks each set of (1 << SET3_SHIFT) gaps (VERY rare cases go to extreme_lags instead)
			static constexpr int SET1_SHIFT = 0;//prior to v0.95, settings were: {18:1,17:2,17:3,uint8_t} ; now considering {8:0,16:3,16:5,uint8_t} and {8:0,14:5,14:6,uint16_t}
			static constexpr int SET2_SHIFT = 5;
			static constexpr int SET3_SHIFT = 7;
			/*
				idea: replace those three piecewise linear gap distance counts with a pseudo floating point gap count
					9 bits of significand and 4 bits of biased exponent means 1<<13 table size, which is *very* reasonable
					and enough that denormalized small values are only up to 1<<9, while overflowing large values aren't needed until 1<<22 or so, which is plenty
					should be good so long as BSF/BSR are fast enough...
					could even do solely by table... but that's problematic since a single table lookup doesn't give enough dynamic range easily
						maybe on the table section have a denormalized region up to 1<<12
						then bits 13-20 would be the psueudo floating point
						anything 1<<20 and 1<<24 would go to a 3rd path, and anything over 1<<24 would go to extreme_lags
			*/
			FixedSizeCount<uint16_t, SIZE1 + SIZE2 + SIZE3> counts;
			std::vector<uint32_t> extreme_lags;
			void increment_lag(uint32_t lag);
			bool autofail{};
			uint32_t last[65536]{};
			int warmup{};
		};
		class LimitedBigGapPrototype final : public TestBaseclass {
		public:
			void init(PractRand::RNGs::vRNG* known_good) override;
			void deinit() override;
			[[nodiscard]] std::string get_name() const override;// {return std::string("LG64");}
			void get_results(std::vector<TestResult>& results) override;

			void test_blocks(TestBlock* data, int numblocks) override;
		protected:
			static constexpr int TOTAL_BITS = 64;//don't change
			static constexpr int TOTAL_BITS_L2 = 6;//log2 of the above
			static constexpr int ZERO_BITS = 4;
			static constexpr int INDEX_BITS = 8; //may not exceed 32 - and even that would take a ton of memory
			static constexpr int CHECK_BITS = TOTAL_BITS - ZERO_BITS - INDEX_BITS;
			static constexpr int CHECK_COUNT_SHIFT = 2;
			static constexpr int MAX_MATCH_LEVEL = CHECK_BITS >> CHECK_COUNT_SHIFT;
			static constexpr int MATCH_LEVELS_L2 = TOTAL_BITS_L2 - CHECK_COUNT_SHIFT;
			static constexpr int MATCH_LEVELS = 1 << MATCH_LEVELS_L2;
			static constexpr int NUM_DISTANCE_BUCKETS = 64;//don't change
			static constexpr int SIZE = 1 << INDEX_BITS;
			static constexpr uint64_t NO_ENTRY = ~uint64_t{0};
			struct Entry {
				uint64_t value;
				uint64_t position;
			};
			std::vector<Entry> last;
			std::vector<Entry> first;
			uint64_t counts[NUM_DISTANCE_BUCKETS * MATCH_LEVELS]{};
			long warmup1{}, warmup2{};
			static long distance_to_bucket(uint64_t gap_value);
			static void bucket_to_distance_range(long distance_bucket, uint64_t& min_distance, uint64_t& max_distance);//inclusive on both sides
			//void handle_gap(uint64_t gap_value);
		};
		/*
			lessons from LimitedGap64Prototype:

			Gap tests significantly larger than 16 bits are viable with enough sacrifices.
			But full 64 bit gaps aren't viable unless you're testing thousands of terabytes.
			No one set of parameters from the above is good for a wide range of test lengths.
			Fortunately, TOTAL_BITS (and thus CHECK_BITS) can be implemented for multiple values simultaneously efficiently.
			I'm currently looking at 3 variants:
				small memory (4 to 8 megabtes) with 8 ZERO_BITS and INDEX_BITS set to 18 or 9, and TOTAL_BITS varying from 32 to 64,
				medium memory (~128 megabytes), with 10 ZERO_BITS and INDEX_BITS set to 23 or so, and TOTAL_BITS varying from 36 to 64,
				and large memory (2 gigabytes) with 12 ZERO_BITS and INDEX_BITS set to 27 or so, and TOTAL_BITS varying from 40 to 64.
			The larger ones aren't as much better as you might expect, but still can reach usable 64 bit gaps faster than the smaller ones, though may be useless on test runs less than a few gigabytes.
			Currently expected useful test length vs TOTAL_BITS vs test size:
				TOTAL_BITS		min test length for 100 gaps, given small memory		same for medium memory			same for large memory
				36								2**29 bytes								2**30 bytes						n/a
				40								2**32 bytes								2**32 bytes						2**33 bytes
				44								2**35 bytes								2**34 bytes						2**35 bytes
				48								2**39 bytes								2**37 bytes						2**37 bytes
				52								2**43 bytes								2**39 bytes						2**39 bytes
				56								2**47? bytes							2**43 bytes						2**41 bytes
				60								2**51? bytes							2**47 bytes						2**44 bytes
				64								2**55? bytes							2**51? bytes					2**47? bytes

			time has passed, later thoughts:
				1. chi-squared test results on this were kinda weird.  They could work, but it was a bit counterintuitive when they would vs when they wouoldn't.
				2. how much of what Gap16 catches can be caught by this?
				3. tradeoffs of the check_bits approach compared to the FPF/FPG/FPM approach?  mixing the two?

				I'm gonna say INDEX_BITS * 2 + ZERO_BITS + (1 to 4), with CHECK_BITS not factoring in at this parameter range?

*/
#if 0 // 0.96 declares this but never defines it
		class LimitedBigGapPrototype2 : public TestBaseclass {
		public:
			LimitedBigGapPrototype2() {}
			void init(PractRand::RNGs::vRNG* known_good) override;
			void deinit() override;
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;

			void test_blocks(TestBlock* data, int numblocks) override;
		protected:
			static constexpr int MINIMUM_ZEROES = 4;
			static constexpr int MAX_EXP = 16;
			static constexpr int SIGNIFICAND_BITS = 8;
			static constexpr int NUM_DISTANCE_BUCKETS = 256;
			static constexpr int MATCH_LEVELS = 32;
			struct Entry {
				uint64_t check;
				uint64_t position;
			};
			struct Platter {
				Entry* last;
				Entry* first;
				uint64_t counts[NUM_DISTANCE_BUCKETS * MATCH_LEVELS];
			};
			long warmup1, warmup2;
			long distance_to_bucket(uint64_t gap_value);
			void bucket_to_distance_range(long distance_bucket, uint64_t& min_distance, uint64_t& max_distance);//inclusive on both sides
			//void handle_gap(uint64_t gap_value);
		};
#endif
		class Rep16 : public TestBaseclass {
		public:
			void init(PractRand::RNGs::vRNG* known_good) override;
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;

			void test_blocks(TestBlock* data, int numblocks) override;
		protected:
			FixedSizeCount<uint8_t, 65536 * 2> counts;
		};
}//PractRand
