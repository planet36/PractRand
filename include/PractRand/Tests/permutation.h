#pragma once

#include "PractRand/test_helpers.h"
#include "PractRand/tests.h"

namespace PractRand::Tests {
		class LPerm16 final : public TestBaseclass {
		public:
			explicit LPerm16(int word_bits_, int passes_at_once_ = 0, int blocks_per_pass_ = 1) : word_bits(word_bits_), blocks_per_pass(blocks_per_pass_), passes_at_once(passes_at_once_) {}
			void init(PractRand::RNGs::vRNG* known_good) override;
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;

			void test_blocks(TestBlock* data, int numblocks) override;

		protected:
			static constexpr int LPERM_BUCKETS = 1 << 15; // do not change
			int word_bits;// 8, 16, 32, or 64 bits; 16 is recommended
			int blocks_till_next_pass{};
			int blocks_per_pass;
			int passes_at_once;
			FixedSizeCount<uint16_t, LPERM_BUCKETS> lperm_counts;//consider: also doing longer range tests on the comparisons done here
		};
		class LPerm16A final : public TestBaseclass {
		public:
			explicit LPerm16A(int word_bits_, int passes_at_once_ = 0, int blocks_per_pass_ = 1) : word_bits(word_bits_), blocks_per_pass(blocks_per_pass_), passes_at_once(passes_at_once_) {}
			void init(PractRand::RNGs::vRNG* known_good) override;
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;

			void test_blocks(TestBlock* data, int numblocks) override;

		protected:
			static constexpr int LPERM_BUCKETS = 1 << 15; // do not change
			int word_bits;// 8, 16, 32, or 64 bits; 16 is recommended
			int blocks_till_next_pass{};
			int blocks_per_pass;
			int passes_at_once;
			FixedSizeCount<uint16_t, LPERM_BUCKETS> lperm_counts;//consider: also doing longer range tests on the comparisons done here
		};


		/*class permutation_simple : public TestBaseclass {
		public:
			virtual void init(PractRand::RNGs::vRNG *known_good);
			virtual std::string get_name() const;
			virtual void get_results(std::vector<TestResult> &results);

			virtual void test_blocks(TestBlock *data, int numblocks);
		protected:
			typedef uint32_t Word;
			// don't change ANYTHING, this is more internal constants than settings, the code is not flexible
			static constexpr int WORD_BITS = 8 * sizeof(Word);
			static constexpr int WORDS_PER_BLOCK = 5;
			static constexpr int POSSSIBLE_ORDERS = 120;
			FixedSizeCount<uint8_t, POSSSIBLE_ORDERS> counts;
			unsigned long index;
			void update_index(Word byte);
		};*/
}//PractRand
