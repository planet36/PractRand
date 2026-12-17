#pragma once

#include "PractRand/test_helpers.h"
#include "PractRand/tests.h"

namespace PractRand {
	namespace Tests {
		/*
			BCFN now has a 3rd parameter.  Set to false it acts like the BCFN in versions 0.90 and earlier.
				Set to false it acts in a broadly similar manner, but is faster.  I don't *think* it's any worse, but am not sure.
			Also, BCFN now has some variants:
				BCFN_FF - slightly slower, but perhaps slightly more powerful?
					looks like it doesn't add much
				//BCFN_MT - MUCH slower, but hopefully more powerful?
					not really implemented yet
		*/
		class BCFN : public TestBaseclass {
		protected:
			static constexpr int LEVELS = 32;
			VariableSizeCount<uint16_t> counts[LEVELS];
			long mask[LEVELS];//there's no reason for an array of this, they should all be the same value, right?
			long cur[LEVELS];
			long even[LEVELS];     // <4 is never used?
			long leftovers[LEVELS];// <4 is never used? <10 not really needed?
			long warmup[LEVELS];   // <4 is never used?
			long tbits;
			long unitsL2;
			long mode;//mode 0 is original skips 0s, mode 1 is 'unbalanced' rounds towards, mode 2 is alternating (high hamming weights on even addresses, low on odd addresses)
			uint64_t blocks;
		public:
			BCFN(int unitsL2_ = 0, int tbits_ = 10, int mode_ = 2);
			void init( PractRand::RNGs::vRNG* known_good ) override;
			void deinit( ) override;
			[[nodiscard]] std::string get_name() const override;
			//virtual double get_result();
			//virtual double result_to_pvalue ( uint64_t blocks, double r );
			void get_results ( std::vector<TestResult>& results ) override;

			void test_blocks(TestBlock* data, int numblocks) override;
			void handle_high_levels_balanced   ( long level, long bits );
			void handle_high_levels_unbalanced(long level, long bits);
			void handle_high_levels_parity(long level, long bits);
		};
		class BCFN_FF : public TestBaseclass {
		protected:
			static constexpr int LEVELS = 32;
			VariableSizeCount<uint16_t> counts[LEVELS];
			//long mask[LEVELS];
			unsigned long mask;
			long cur[LEVELS];
			bool even[LEVELS];     // <4 is never used?
			long leftovers[LEVELS];// <4 is never used? <10 not really needed?
			long warmup[LEVELS];   // <4 is never used?

			//review the optimizations near the end of test_blocks() before reducing this value
			static constexpr int COUNTS2_SIZE = 256;
			uint64_t counts2[LEVELS][COUNTS2_SIZE];
			std::vector<int32_t> extreme_counts2[LEVELS];// <= 1 in a hundred million events
			long shifts[LEVELS];

			long tbits;
			long unitsL2;

			bool unbalanced;
			uint64_t blocks;
		public:
			BCFN_FF(int unitsL2_ = 0, int tbits_ = 10, bool unbalanced_ = true);
			void init( PractRand::RNGs::vRNG* known_good ) override;
			void deinit( ) override;
			[[nodiscard]] std::string get_name() const override;
			//virtual double get_result();
			//virtual double result_to_pvalue ( uint64_t blocks, double r );
			void get_results ( std::vector<TestResult>& results ) override;

			void test_blocks(TestBlock* data, int numblocks) override;
			void handle_high_levels ( int level, int bits );
		};
	}//Tests
}//PractRand
