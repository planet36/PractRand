#pragma once

#include "PractRand/tests.h"

#include <bit>

namespace PractRand::Tests {
		class NearSeq final : public TestBaseclass {
		protected:
			using Word = uint64_t;
				/*
					parameterizations of interest:
						blocks*bits=core		thresholds				evaluation
					word			extra bits			derived
					32	14x8=112	128			2/3		87.5, 35 M		meh
					64	9x7=63		128			1/2		1.2 K, 268 M	???
					64	12x5=60		128			1/2		1, 129 K
					64	10x12=120	128			3/4		13 K, 227 M
					32?	10x4=40		64			0/1		110, 1 B
					64	8x8=64		128			2/3		13, 20 K
					32	8x8=64		64?			1/2		20 K, 13 B
					32	8x4=32		64			0/1		43, 17 M
				*/

			static constexpr int WORD_BITS = sizeof(Word)* 8;
			static constexpr int WORD_BITS_L2 = std::countr_zero(sizeof(Word)* 8);
			static constexpr int NUM_BUCKETS_L2 = 9;
			static constexpr int NUM_BUCKETS = 1 << NUM_BUCKETS_L2;
			static constexpr int BITS_PER_BLOCK = 7;
			static constexpr int BLOCKS_PER_CORE = NUM_BUCKETS_L2;
			static constexpr int CORE_SEQUENCE_BITS = BLOCKS_PER_CORE * BITS_PER_BLOCK;

			static constexpr int CORE_WORDS = (CORE_SEQUENCE_BITS + WORD_BITS - 1) / WORD_BITS;
			static constexpr int EXTRA_WORDS = 2;
			static constexpr int SEQUENCE_WORDS = CORE_WORDS + EXTRA_WORDS;
			static constexpr int SEQUENCE_BITS = SEQUENCE_WORDS * WORD_BITS;
			static constexpr int SEQUENCE_WORD_OFFSET = (EXTRA_WORDS + 1) / 2;
			static constexpr int MAX_ERRORS_PER_BLOCK = 2;
			static constexpr int GOOD_ERRORS_PER_BLOCK = 1;

			static constexpr int MAX_CORE_DISTANCES = CORE_SEQUENCE_BITS / 2;//distances of this much or higher get combined with (one less than this)
			//static constexpr int AX_CORE_DISTANCES = MAX_ERRORS_PER_BLOCK * BLOCKS_PER_CORE;//distances of this much or higher get combined with (one less than this)
			//static constexpr int ARES_THRESHOLD = 8;//core distances less than or equal to this are required for rares
			//static constexpr int ARES_SIZE_L2 = 16;
			struct Bucket {
				uint64_t sequence[SEQUENCE_WORDS];
			};
			Bucket buckets[NUM_BUCKETS]{};
			uint64_t core_distances[MAX_CORE_DISTANCES]{};
			uint64_t sum_extra_distances[MAX_CORE_DISTANCES]{};//sum of all overall distances at a given core distances... divide by the same index on core_distance to get the average
			//uint32_t rare_index;
			//uint32_t rare_warmup;
			//FixedSizeCount<uint16_t, 1 << RARES_SIZE_L2> count_rares;
			//FixedSizeCount<uint16_t, NUM_BUCKETS * EXTRA_WORDS * 16> count_region;
			//void handle_rare(uint8_t one);
			uint8_t* lookup_table{nullptr};//used by core_to_index
			uint8_t* lookup_table2{};//used by is_core_good
			int core_to_index(const Word* core) const;//returns -1 on invalid core
			int is_core_good(const Word* core) const;
			int get_core_distance(const Word* core, int bucket_index) const;
			int get_extra_distance(const Word* core, int bucket_index) const;
		public:
			NearSeq();
			void init(PractRand::RNGs::vRNG* known_good) override;
			void deinit() override;
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;

			void test_blocks(TestBlock* data, int numblocks) override;
		};
		class NearSeq2 final : public TestBaseclass {
		protected:
			using Word = uint64_t;
				/*
				parameterizations of interest:
				blocks*bits=core		thresholds				evaluation
				word			extra bits			derived
				32	14x8=112	128			2/3		87.5, 35 M		meh
				64	9x7=63		128			1/2		1.2 K, 268 M	???
				64	12x5=60		128			1/2		1, 129 K
				64	10x12=120	128			3/4		13 K, 227 M
				32?	10x4=40		64			0/1		110, 1 B
				64	8x8=64		128			2/3		13, 20 K
				32	8x8=64		64?			1/2		20 K, 13 B
				32	8x4=32		64			0/1		43, 17 M

				64	8x16=128	128?		5/6/7	65, 549, 263K
				64	4x32=128	128?		10-13	49, 465, 6784, 159K
				32	8x32=256	64?			12-14	62, 2446, 216K
				64	4x64=256	128?		23-28	47, 217, 1236, 8740, 77K, 868K

				*/

			// stride is one Word
			static constexpr int WORD_BITS = sizeof(Word)* 8;
			static constexpr int WORD_BITS_L2 = std::countr_zero(sizeof(Word)* 8);
			static constexpr int NUM_BUCKETS_L2 = 4;
			static constexpr int NUM_BUCKETS = 1 << NUM_BUCKETS_L2;
			static constexpr int BITS_PER_BLOCK = 64;
			static constexpr Word BLOCK_MASK = ~Word{0} >> (WORD_BITS - BITS_PER_BLOCK);

			static constexpr int BLOCKS_PER_CORE = NUM_BUCKETS_L2;
			static constexpr int CORE_SEQUENCE_BITS = BLOCKS_PER_CORE * BITS_PER_BLOCK;

			static constexpr int CORE_WORDS = (CORE_SEQUENCE_BITS + WORD_BITS - 1) / WORD_BITS;
			static constexpr int EXTRA1_FULL_WORDS = 2;//should be an even number, otherwise call it an invalid parameterization
			static constexpr int EXTRA2_FULL_WORDS = 2;//should be an even number, otherwise call it an invalid parameterization
			static constexpr int EXTRA1_PARTIAL_WORD_BITS = CORE_WORDS * WORD_BITS - CORE_SEQUENCE_BITS; //should be less than 1 word, otherwise call it an invalid parameterization
			static constexpr int EXTRA1_BITS = EXTRA1_FULL_WORDS * WORD_BITS + EXTRA1_PARTIAL_WORD_BITS;
			//static constexpr int EXTRA2_BYTES = EXTRA_FULL_WORDS *;
			static constexpr int SEQUENCE_WORDS = CORE_WORDS + EXTRA1_FULL_WORDS;
			static constexpr int SEQUENCE_BITS = SEQUENCE_WORDS * WORD_BITS;
			static constexpr int SEQUENCE_WORD_OFFSET = EXTRA1_FULL_WORDS / 2;
			static constexpr int MAX_HDIST_PER_BLOCK = 27;
			static constexpr int MAX_TOTAL_HDIST = MAX_HDIST_PER_BLOCK * BLOCKS_PER_CORE;
			//static constexpr int MAX_CONCEIVABLE_HDIST = BLOCKS_PER_CORE * (BITS_PER_BLOCK / 2);
			static constexpr int HDIST_BINS = 16;
			static constexpr int HDIST_BIN_SHIFT = 2;

			static constexpr int MAX_LOOKUP_L2 = 12;//otherwise the tables get too big
			static constexpr int CHECK_VALIDITY_EARLY = 0;//if true, checks for a bad core after each block for the first word, then once per word thereafter
			struct Bucket {
				//Word ideal_sequence[SEQUENCE_WORDS];
				uint64_t core_hdist[MAX_TOTAL_HDIST + 1];
				uint64_t extra_counts[HDIST_BINS][EXTRA1_BITS];
				//uint64_t extra_data[HDIST_BINS][EXTRA_BYTES]
				void reset();
			};
			Bucket buckets[NUM_BUCKETS]{};

			//uint64_t _total_cores;
			//uint64_t _total_valid_cores;
			//uint64_t _total_invalid_cores;

			double prob_of_valid_block{};
			double prob_of_valid_core{};
			uint64_t base_chances[MAX_HDIST_PER_BLOCK + 1]{};
			uint64_t total_base_chances{};
			double base_probs[MAX_HDIST_PER_BLOCK + 1]{};
			double normalized_base_probs[MAX_HDIST_PER_BLOCK + 1]{};
			double full_probs[MAX_TOTAL_HDIST + 1]{};
			double hdist_bin_probs[HDIST_BINS]{};
			double hdist_scores[MAX_TOTAL_HDIST + 1]{};

			int8_t* lookup_table1{nullptr};//bit 7: valid or invalid value for a core block, bit 0: high or low value for core block
			uint8_t* lookup_table2{nullptr};//hamming distance from idealized value for core block
			uint8_t* lookup_table3{nullptr};//hdist -> bin

			[[nodiscard]] int8_t lookup1(Word value) const {
				if constexpr (BITS_PER_BLOCK < WORD_BITS) value &= BLOCK_MASK;
				if constexpr (BITS_PER_BLOCK <= MAX_LOOKUP_L2) return lookup_table1[value];
				else if constexpr (BITS_PER_BLOCK <= 16) return lookup_table1[std::popcount(static_cast<uint16_t>(value))];
				else if constexpr (BITS_PER_BLOCK <= 32) return lookup_table1[std::popcount(static_cast<uint32_t>(value))];
				else return lookup_table1[std::popcount(value)];
			}
			[[nodiscard]] int32_t _lookup1(Word value) const {
				if constexpr (BITS_PER_BLOCK <= MAX_LOOKUP_L2) return lookup_table1[value];
				else if constexpr (BITS_PER_BLOCK <= 16) return lookup_table1[std::popcount(static_cast<uint16_t>(value))];
				else if constexpr (BITS_PER_BLOCK <= 32) return lookup_table1[std::popcount(static_cast<uint32_t>(value))];
				else return lookup_table1[std::popcount(value)];
			}
			[[nodiscard]] uint32_t _lookup2(Word value) const {
				if constexpr (BITS_PER_BLOCK <= MAX_LOOKUP_L2) return lookup_table2[value];
				else if constexpr (BITS_PER_BLOCK <= 16) return lookup_table2[std::popcount(static_cast<uint16_t>(value))];
				else if constexpr (BITS_PER_BLOCK <= 32) return lookup_table2[std::popcount(static_cast<uint32_t>(value))];
				else return lookup_table2[std::popcount(value)];
			}
			void analyze_block(Word block_value, long& bucket, int bucket_bit, long& hdist) const {
				if constexpr (BITS_PER_BLOCK < WORD_BITS) block_value &= BLOCK_MASK;
				bucket |= (_lookup1(block_value) & 1) << bucket_bit;
				hdist += _lookup2(block_value);
			}
			[[nodiscard]] int get_hdist_bin(int hdist) const;
			[[nodiscard]] bool is_word_bad(Word word) const;
			bool is_core_bad(const Word* core) const;
			void core_analysis(const Word* core, int& index, int& ham) const;//only call on valid cores
			static void count_ones_distribution(Word bits, uint64_t* counts, int num = WORD_BITS);
		public:
			NearSeq2();
			void init(PractRand::RNGs::vRNG* known_good) override;
			void deinit() override;
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;

			void test_blocks(TestBlock* data, int numblocks) override;
		};
		class NearSeq3 final : public TestBaseclass {
				/*
					NEWEST PLAN:
						look for aligned blocks of 64,128,256,512,etc bits that have unusually low hamming weights
						unusual defined as 1/1K, 1/1M, 1/1B, etc
							but there is no value to (much) less than the best available rarity, is there?
						for the last ~64 such blocks, record the preceding block and following block
							actually, might as well just stop once the max is reached?
						record & test the hamming distance distribution among preceding & following blocks
							not a chi-squared (or equivalent) test - the events we're looking for will be too low likelyhood
								do something like what we did for BRank
							theoretically, using the same block more than twice biases the results, and we use them a LOT more than twice eventually
								but in practice I think we can ignore that, so long as the number of times used is less than the dimensionality, which has a minimum of 64
						ideally also checking the hamming distance distribution among center blocks, but what it should be is too hard to figure out

					DONE:
						this idea was significantly more actionable than prior ones
						still need to support larger block sizes - it's currently capping out at 512 bytes, could up that to 8KB without too much work
						but there's not a lot of point
						could also look at the number of cores meeting the tightest threshold too?

					*/
			using Word = uint64_t;

			static constexpr int BITS_PER_WORD = sizeof(Word) * 8;
			static constexpr int NUM_SIZES = 7;
			static constexpr int BUNCH_SIZE = 2048;
			static constexpr int DUMP_ALL_ON_THRESHOLD_CHANGE = 0;
			static constexpr int THRESHOLD_TIGHTENING_FRACTION = 500;//out of 1,000
			//uint32_t current_thresholds[NUM_SIZES];
			//uint32_t partial_counts[NUM_SIZES];
			struct ScoringData {
				uint32_t threshold{};
				uint32_t total_pairs{};
				uint16_t count{};
				uint16_t flushed{};
				int16_t core_count{};
				double score_hw_pre{};
				double score_hw_post{};
				double score_hw_core{};
				double score_hw_both{};
				double score_pd_pre{};
				double score_pd_post{};
				//double score_pd_core;
				double score_pd_both{};
				// count times the per-sample skewness, which is the third cumulant in units of
				// the per-sample variance
				double skew_hw_both{};
				double skew_hw_core{};
				double skew_pd_both{};
				// twice the summed covariances between the hw:both terms of adjacent samples,
				// each already decayed from its partner's epoch to this one
				double pair_cov_hw_both{};
			};
			struct PerSizeData {
				int32_t threshold{};//inclusive
				int32_t count{};
				int32_t max_count{};//should be some function of block size... possibly quite large for block size 1
				uint32_t num_bits{};
				uint32_t partial_hw{};
				uint8_t size_index{};
				bool even{};
				//bool warmup_needed;//not used for anything smaller than 1 KB

				std::vector<ScoringData> old_thresholds;

				std::vector<Word> raw_core;
				std::vector<Word> raw_pre_;
				std::vector<Word> raw_post;
				std::vector<int32_t> hw_core;
				std::vector<int32_t> hw_pre_;
				std::vector<int32_t> hw_post;

				/*
				When two stored samples are adjacent in the stream, each one's core is a
				half of the other one's double-width block.  Both cores were selected for
				low weight, so their hw:both terms are correlated, and that covariance
				joins hw:both's variance.

				A sample's link records the core weight of each adjacent partner (-1 for
				none) and the epoch at which that partner was scored (-1 while it's still
				held).  A partner that is still held sits in the next or previous slot.
				*/
				struct PairLink {
					int32_t prev_core = -1;
					int32_t prev_epoch = -1;
					int32_t next_core = -1;
					int32_t next_epoch = -1;
				};
				std::vector<PairLink> pair_links;
				/// expected hw:both term given one half's weight, by weight, filled on demand
				std::vector<double> pair_g;
				/// stream position, in words, of the current test_blocks() call's first block
				const Word* stream_base{};
				int64_t stream_base_index{};
				/// stream position of the last stored sample
				int64_t last_pos{};

				//double running_score_core;
				void tighten_threshold();
				void handle_sample(long weight, Word* position);
				long do_scoring(ScoringData& data, bool filter);
			};
			/// how much each tightening of the threshold discounts the scores before it
			static double step_mult();
			static double _basic_hw_scoring_function(std::vector<double>& pdf, std::vector<double>& cdf, long hw);
			PerSizeData per_size_data[NUM_SIZES];
			void handle_excess_sizes(long si, long hw, Word* data);

		public:
			NearSeq3();
			void init(PractRand::RNGs::vRNG* known_good) override;
			void deinit() override;
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;
			//int get_blocks_to_repeat() const;

			void test_blocks(TestBlock* data, int numblocks) override;
		};

		/*class NLHWE : public TestBaseclass {
			typedef uint64_t Word;
			typedef uint8_t Category;
			typedef uint16_t Position;
			static constexpr int WINDOW_SIZE = 32768;
			static constexpr int WORDS_PER_BLOCK_L2 = 1;
			static constexpr int NUM_CATS = 3 + sizeof(Word)+WORDS_PER_BLOCK_L2 + 0;
			long warmup;
			//Word history_window[WINDOW_SIZE];
			Category history_cats[WINDOW_SIZE * ];
			Position prior_occurance[WINDOW_SIZE];
			uint64_t count_cats[NUM_CATS];
			Position last_occurance[NUM_CATS];

			uint64_t total_in_window;
			Category block_to_category(Word *block);
		public:
			NLHWE();
			//~NLHWE();
			virtual void init(PractRand::RNGs::vRNG *known_good);
			//virtual void deinit();
			virtual std::string get_name() const;
			virtual void get_results(std::vector<TestResult> &results);

			virtual void test_blocks(TestBlock *data, int numblocks);
		};*/

#if 0
		class LHWSCN : public TestBaseclass {//low-hamming-weight sequence correlation, N-level
			using Word = uint64_t;//do not change, it's kinda hardwired to 64 bits words
			using Classification = uint16_t;
			using Index = uint16_t;
			//static constexpr int WINDOW_SIZE = 32768;
			//static constexpr int WORDS_PER_BLOCK_L2 = 1;
			//static constexpr int NUM_CATS = 3 + sizeof(Word)+WORDS_PER_BLOCK_L2 + 0;
			static constexpr int WORD_BITS_L2 = 6;//do not change
			static constexpr int BLOCK_BITS_L2 = TestBlock::SIZE_L2 + 3;
			static constexpr int SAMPLES_KEPT = 1024;
			static constexpr int MAX_MINIMUM_LEVEL = BLOCK_BITS_L2 - WORD_BITS_L2;// 1 KB
			static constexpr int MAX_LEVELS = 8 + MAX_MINIMUM_LEVEL;
			PractRand::RNGs::LightWeight::arbee internal_rng; // round corner-cases randomly to preserve distribution
			//int lowest_level;
			struct LevelData {
				struct SampleData {
					uint64_t weight;
					Classification cat;
					Index index;
				};
#endif
}//PractRand
