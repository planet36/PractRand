#pragma once

#include "PractRand/test_helpers.h"
#include "PractRand/tests.h"

namespace PractRand::Internals::XBG_helpers { class BitMatrix; }

namespace PractRand::Tests {
		//class BitMatrix;


		class BRank final : public TestBaseclass {
		public:
			explicit BRank(
				uint32_t rate_hl2_ // 2 * log2(time units per KB)
				);
			void init(PractRand::RNGs::vRNG* known_good) override;
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;
			void deinit() override;

			void test_blocks(TestBlock* data, int numblocks) override;
		protected:
			//configuration:
			uint32_t rate_hl2;
			int64_t rate;

			//partially complete matrix:
			void finish_matrix();
			Internals::XBG_helpers::BitMatrix* in_progress{nullptr};
			int64_t blocks_in_progress{};
			//uint64_t blocks_needed;

			//scoring:
			static constexpr int BASE_RANKS = 16;
			double base_probs[BASE_RANKS]{};
			double base_scores[BASE_RANKS]{};
			double get_score(long relative_rank);
			uint64_t rank_counts[BASE_RANKS]{};
			double rank_expected{};
			double rank_deviation{};
			int64_t total_count{};//total number of matrices so far
			double total_score{};//
			int64_t total_rank{};//sum of binary ranks of all matrices so far
			int64_t first_fail_size{};

			//waiting stuff:
			[[nodiscard]] static int64_t time_for_size(int64_t matrix_size);
			[[nodiscard]] static int64_t calculate_size_step(int64_t matrix_size);
			int64_t time_till_next_matrix{};
			int64_t current_size{}, size_step{}, last_size{};
		};
		class BRank_old final : public TestBaseclass {
		public:
			explicit BRank_old(
				uint32_t rate_hl2_ // 2 * log2(time units per KB)
			);
			void init( PractRand::RNGs::vRNG* known_good ) override;
			[[nodiscard]] std::string get_name() const override;
			void get_results ( std::vector<TestResult>& results ) override;
			void deinit() override;

			void test_blocks(TestBlock* data, int numblocks) override;
		protected:
			uint32_t rate_hl2;
			int64_t rate;

			void pick_next_size();
			void finish_matrix();

			int64_t saved_time{};

			//partially complete matrix:
			Internals::XBG_helpers::BitMatrix* in_progress{nullptr};
			int32_t blocks_in_progress{};
			int size_index{};//which PerSize is active atm?

			//stats:
			class PerSize {
			public:
				//PerSize() {}
				int32_t size{};
				int64_t time_per{};
				uint64_t total{};
				static constexpr int NUM_COUNTS = 10;
				static constexpr int MAX_OUTLIERS = 100;
				uint64_t counts[NUM_COUNTS]{};

				uint64_t outliers_overflow{};
				std::vector<uint32_t> outliers;
				void reset();
			};
			std::vector<PerSize> ps;

		};
}//PractRand
