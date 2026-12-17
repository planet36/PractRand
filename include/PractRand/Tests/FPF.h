#pragma once

#include "PractRand/test_helpers.h"
#include "PractRand/tests.h"

namespace PractRand {
	namespace Tests {
		class FPF : public TestBaseclass {
		protected:
			static constexpr int MAX_SIG_BITS = 16;
			//static constexpr int DIRECTION = 0; //0 = low to high, 1 = high to low
			//static unsigned long count_leading_zeroes32( uint32_t value );
			const int sig_bits, exp_bits;
			const int stride_bits_L2;
			VariableSizeCount<uint8_t> counts;
		public:
			FPF(int stride_bits_L2_ = 3, int sig_bits_ = 8, int exp_bits_ = 4);
			void init( PractRand::RNGs::vRNG* known_good ) override;
			void deinit( ) override;
			[[nodiscard]] std::string get_name() const override;
			void get_results ( std::vector<TestResult>& results ) override;
			//virtual double get_result();
		//	virtual double result_to_pvalue ( uint64_t blocks, double r );

			void test_blocks(TestBlock* data, int numblocks) override;
		};
	}//Tests
}//PractRand
