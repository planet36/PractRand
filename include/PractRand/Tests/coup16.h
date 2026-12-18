#pragma once

#include "PractRand/test_helpers.h"
#include "PractRand/tests.h"

#include <bit>

namespace PractRand::Tests {
		class Coup16 final : public TestBaseclass {
		protected:
			static constexpr int S = 65536 / 32;
			uint32_t flags[S]{};
			FixedSizeCount<uint8_t, 65536> counts;
			//to do: also measure sequential correlation, or do something like BCFN on whether or not each sample is >= the expected value
		public:
			Coup16() = default;
			void init(PractRand::RNGs::vRNG* known_good) override;
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;
			void test_blocks(TestBlock* data, int numblocks) override;
		};

		class Coup32 final : public TestBaseclass {
		protected:
			using BitmapWord = uint64_t;//must be either 64 bit or 32 bit
			static constexpr int BITMAP_WORD_BITS_L2 = std::countr_zero(sizeof(BitmapWord) * 8);
			static constexpr int COUPON_BITS = 32; // hardwired to 32, don't change
			BitmapWord bitmap[1ULL << (COUPON_BITS - BITMAP_WORD_BITS_L2)]{};
			uint64_t set_start_position{};
			uint64_t filled_words{};
			uint64_t num_complete_sets{};
			double sum_log2_set_size{};
			double sum_sqr_log2_set_size{};
		public:
			Coup32() = default;
			void handle_set_completion(uint64_t position);
			void init(PractRand::RNGs::vRNG* known_good) override;
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;
			void test_blocks(TestBlock* data, int numblocks) override;
		};
}//PractRand
