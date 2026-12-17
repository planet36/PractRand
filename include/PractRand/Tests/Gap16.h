#pragma once

#include "PractRand/test_helpers.h"
#include "PractRand/tests.h"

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
