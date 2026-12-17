#pragma once

#include "PractRand/tests.h"

#include <compare>

namespace PractRand::Tests {
		class Birthday32 final : public TestBaseclass {
			static constexpr int BUFFER_SIZE_L2 = 12; // must be at least 8
			static constexpr int BUFFER_SIZE = 1 << BUFFER_SIZE_L2;
			static constexpr int MAX_DUPLICATES = 32;
			uint32_t buffer[1 << BUFFER_SIZE_L2]{};
			uint64_t counts[MAX_DUPLICATES]{};
			int num_buffered{};
			void flush_buffer();
		public:
			Birthday32();
			void init(PractRand::RNGs::vRNG* known_good) override;
			//virtual void deinit();
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;

			void test_blocks(TestBlock* data, int numblocks) override;
		};
		class Birthday64 final : public TestBaseclass {
			static constexpr int BUFFER_SIZE_L2 = 23; // must be at least 7
			static constexpr int BUFFER_SIZE = 1 << BUFFER_SIZE_L2;
			static constexpr int MAX_DUPLICATES = 64;
			static constexpr int SORT_HELPER_BITS = 10;
			uint64_t buffer[1 << BUFFER_SIZE_L2]{};
			uint64_t counts[MAX_DUPLICATES]{};
			static void _histogram_in_place_sort64(uint64_t* buffer, long length, long bits_already, uint32_t region_counts[1 << SORT_HELPER_BITS]);
			static void _histogram_in_place_sort64(uint64_t* base, long length);
			static void _histogram_sort64(uint64_t* buffer, long length, long bits_already, uint32_t region_counts[1 << SORT_HELPER_BITS]);
			static void _histogram_sort64(uint64_t* base, long length);
			int num_buffered{};
			void flush_buffer();
		public:
			Birthday64();
			void init(PractRand::RNGs::vRNG* known_good) override;
			//virtual void deinit();
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;

			void test_blocks(TestBlock* data, int numblocks) override;
		};
		namespace BirthdayHelpers {
			constexpr int SORT_HELPER_BITS = 8;
			struct i128 {
				uint64_t low;
				uint64_t high;
				bool operator==(const i128& other) const {
					return high == other.high && low == other.low;
				}
#if 0
				bool operator<(const i128& other) const {
					if (high < other.high) return true;
					if (high > other.high) return false;
					return low < other.low;
				}
#endif
				std::strong_ordering operator<=>(const i128& other) const {
					if (high != other.high) return high <=> other.high;
					return low <=> other.low;
				}
				i128 operator-(const i128& other) const {
					i128 rv{};
					rv.high = high - other.high;
					rv.low = low - other.low;
					rv.high -= other.low > low ? 1 : 0;
					return rv;
				}
			};

			// this is the fastest in-place sort I've tried so far
			// in-place is important if I want to sort something huge without assuming I can allocate a comparable amount of memory to help with the sorting
			void histogram_in_place_sort128(i128* buffer, uint64_t length, long bits_already, uint64_t region_counts[1 << SORT_HELPER_BITS]);
			void histogram_in_place_sort128(i128* base, uint64_t length, long bits_already = 0);

			// ..but sometimes I'm sorting smaller buffers, with pre-allocated regions to sort into..., so maybe another interface for that would help
			void histogram_sort_and_copy(i128* buffer, i128* dest, uint64_t length, long bits_already, uint64_t region_counts[1 << SORT_HELPER_BITS]);
			void histogram_sort_and_copy(i128* buffer, i128* dest, uint64_t length, long bits_already = 0);
			//possibly faster algorithm for the same interface?
			void radix_sort_and_copy(i128* buffer, i128* dest, uint64_t length, long bits_already = 0);

			void _sorted_deltas_of_sorted_values(i128* base, long length_L2, uint64_t freq_counts[1 << SORT_HELPER_BITS]);
			void _sorted_deltas_of_sorted_values(i128* base, long length_L2);

			void histogram_in_place_sort64(uint64_t* buffer, uint64_t length, long bits_already, uint64_t region_counts[1 << SORT_HELPER_BITS]);
			void histogram_in_place_sort64(uint64_t* buffer, uint64_t length, long bits_already = 0);
		};
		class BirthdayLamda1 : public TestBaseclass {
		protected:
			//optimized for lambda=1, few runs, as described in "On the performance of birthday spacings tests with certain families of random number generators" (L'ecuyer & Simard, 2001)
			//using namespace BirthdayHelpers; using BirthdayHelpers::i128// these are illegal in C++, I guess instead I'll try:
			using i128 = BirthdayHelpers::i128;
			static constexpr int SORT_HELPER_BITS = BirthdayHelpers::SORT_HELPER_BITS;
			static constexpr int DO_LARGEST_SPACING = 1;
			bool autofail{};
			uint64_t sort_helper_counts[1 << SORT_HELPER_BITS]{};
			//i128 buffer[1 << BUFFER_SIZE_L2];//can't have arrays this large inside a class due to object file or executable file format constraints
			//std::vector<i128> buffer;// ... and the STL vector implementation I'm using throws some kind of exception if it exceeds about 4 GB or so
			i128* buffer;
			uint64_t num_buffered{};
			virtual uint64_t flush_buffer();
			double duplicates;
			double expected_duplicates;
			double longest_spacing{};
			int buffer_size_L2;
			int bits_to_use;
		public:
			explicit BirthdayLamda1(int buffer_size_L2_ = 26);
			~BirthdayLamda1() override;
			BirthdayLamda1(const BirthdayLamda1&) = delete;
			BirthdayLamda1& operator=(const BirthdayLamda1&) = delete;
			BirthdayLamda1(BirthdayLamda1&&) = delete;
			BirthdayLamda1& operator=(BirthdayLamda1&&) = delete;
			void init(PractRand::RNGs::vRNG* known_good) override;
			//virtual void deinit();
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;

			void test_blocks(TestBlock* data, int numblocks) override;
		};
		/*
		class BirthdaySystematic64 {
			// does Birthday Spacings test on 64 bit integers
			// if a result is requested mid-buffer, the buffer will be sorted and processed but the contents left reusable and the results treated as ephemeral
			// generally, the buffer size is aimed to have a lambda value of about 1 when using all 64 bits
			// multiple tests are combined by simply adding their observed duplicated and expected duplicates
			// currently undecided on whether or not early use of the buffer will suppress some bits or not
			static constexpr int BUFSIZE_L2 = 22;
			static constexpr int BUFSIZE = 1 << BUFSIZE_L2;
			uint64_t buffer[BUFSIZE];
			uint64_t elements_buffered;
			uint64_t num_sorted; // this many elements in the buffer are already sorted, starting at the beginning, potentially allowing optimization to the final sorting of its contents
			uint64_t observed_duplicates;
			double expected_duplicates;
			uint64_t evaluate_buffer();
		public:
			;
		};*/
		class BirthdaySystematic128 final : public BirthdayLamda1 {
			// similar to BirthdayLambda1 above
			// but if a result is requested before the first sample is ready, it will return a result for a partial buffer
			// and attempts to have everything optimized for the possibility of that partial-buffer case
			uint64_t flush_buffer() override;
			static uint64_t get_target_num_at_bufsize(int bufsize_L2_);
			unsigned int already_sorted{};//if this is half of (1ull << bufsize_L2) then incomplete_duplicates should hold

			double score{};//for scoring method 2
			static double evaluate_score(double lambda, uint64_t duplicates);

			void do_incomplete_buffer();
			double incomplete_duplicates{};
			double incomplete_expected_duplicates{};
		public:
			explicit BirthdaySystematic128(int max_bufsize_L2_ = 28);
			void init(PractRand::RNGs::vRNG* known_good) override;
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;
			void test_blocks(TestBlock* data, int numblocks) override;
		};
		class BirthdayAlt final : public TestBaseclass {
			//as for BirthdayLambda1, but:
			// keep all bits regardless of buffer size, just count an adjusting range of near deltas as if they were exact matches (or score them based upon how exact they are?)
			// try filtering the initial samples range, as if it was a small part of a larger sort buffer
			using i128 = BirthdayHelpers::i128;
			static constexpr int SORT_HELPER_BITS = BirthdayHelpers::SORT_HELPER_BITS;
			//static constexpr int FILTER_BITS = 0;
			//i128 buffer[1 << BUFFER_SIZE_L2];
			//std::vector<i128> buffer;
			i128* buffer;
			int num_buffered{};
			int buffer_size_L2;
			int filter_bits;
			uint64_t sort_helper_counts[1 << SORT_HELPER_BITS]{};
			bool autofail{};
			void flush_buffer();

			double score_sum_log{};
			double score_sum_log2{};
			double score_sum_log_sqr{};
			uint64_t count{};
			static void _lookup_constants(int table_size_L2, long double* offset, long double* deviation, long double* sample_size);
		public:
			explicit BirthdayAlt(int buffer_size_L2_, int filter_bits_ = 0);
			~BirthdayAlt() override;
			BirthdayAlt(const BirthdayAlt&) = delete;
			BirthdayAlt& operator=(const BirthdayAlt&) = delete;
			BirthdayAlt(BirthdayAlt&&) = delete;
			BirthdayAlt& operator=(BirthdayAlt&&) = delete;
			void init(PractRand::RNGs::vRNG* known_good) override;
			//virtual void deinit();
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;

			void test_blocks(TestBlock* data, int numblocks) override;
		};
		class BirthdaySystematic2 final : public TestBaseclass {
			// Birthday test
			// on short tests, it reduces bits tested (first it refuses to return results at all, then 19 bits, then 22, 25, 28, 31, 34, 37, 40, 43, 46, 49, 52, 55, 58, 61, and finally 64)
			// on longer tests it's a 64 bit birthday tests that adds progressively tighter filtering (no filtering, then only if bit65 is 0, then only if bit66 is also 0, etc)
			// minimum usable test length varies depending upon settings, might be around 1 MB
			// this one actually works, in the standard usage scenario for PractRand, it's going in the core set (at a low priority, but still)
			// also, this finally confirms that filtering works as intended, producing solid-looking results:
			//
			//	skip_level=0
			//	BUFFER_SIZE_L2		23		23		25		25
			//	DISABLE_FILTERING	0		1		0		1
			//	LAMBDA_PER_LEVEL	128		128		128		128
			//	size (in MB)		64		64		256		256
			//  np2clcg2_60			33		33		29		30
			//	np2clcg2_64			38		39		35		35
			//	np2clcg2_67			41		>44		39		>43
			//
			// filtering also speeds things up, eventually - it's about 700 seconds per terabyte assymptotically, plus about 60 seconds of startup overhead, in my testing
			// while unfiltered it's maybe 17 times that assymptotically
			// the speed gains take quite a while to fully take effect though
			//static constexpr int BUFFER_SIZE_L2 = 24; // minimum 22, max 25, at the moment ; 22 is a 32 MB buffer, 23 is a 64 MB buffer, 24 is 128 MB, 25 is 256 MB
			//static constexpr int BUFFER_SIZE = 1 << BUFFER_SIZE_L2;
			static constexpr int TEST_BITS_MIN = 18;
			static constexpr int TEST_BITS_STEP = 1; // probably leave at 1?
			static constexpr int VALUES_PER_BLOCK = 64; //max 64, could reduce to 16 or 32 as a substitute for increasing skip_level, but that's not recommended
			static constexpr int LAMBDA_PER_LEVEL = 128;//don't increase above 128, the aproximation as poisson distribution breaks down if it's too high ; higher values are better for p-value granularity and should be slightly worse for actual test sensitivity
			static constexpr int DISABLE_FILTERING = 0;

			uint64_t* buffer;
			int64_t num_buffered{};
			int64_t num_sorted{};
			int64_t buffer_size_L2;
			int64_t total_flushes{};
			uint64_t filter_check_mask{};//any value that is non-zero when the upper 64 bits get anded by this gets discarded
			long filter_bits{};

			double cur_lambda{};
			int64_t cur_duplicates{};
			int64_t cur_bday_bits{};
			double old_lambda{};
			int64_t old_duplicates{};

			int64_t skips_left{};
			const int64_t skip_level;
			bool autofail{};//currently there is no actual way to trigger this

			static double calculate_poisson_suspicion(double lambda, int64_t num_duplicates);
			void tighten_filter();//called by flush_buffer, when cur_lambda gets too high
			void flush_buffer();//called when buffer is full
			void update_partial_buffer_results();//called only on the very first buffer, before it fills
		public:
			BirthdaySystematic2(int skip_level_, int buffer_size_L2_);
			~BirthdaySystematic2() override;
			BirthdaySystematic2(const BirthdaySystematic2&) = delete;
			BirthdaySystematic2& operator=(const BirthdaySystematic2&) = delete;
			BirthdaySystematic2(BirthdaySystematic2&&) = delete;
			BirthdaySystematic2& operator=(BirthdaySystematic2&&) = delete;
			void init(PractRand::RNGs::vRNG* known_good) override;
			[[nodiscard]] std::string get_name() const override;
			void get_results(std::vector<TestResult>& results) override;
			void test_blocks(TestBlock* data, int numblocks) override;
		};
}//PractRand
