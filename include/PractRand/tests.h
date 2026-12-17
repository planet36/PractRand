#pragma once

#include <cstdint>
#include <string>
#include <vector>


namespace PractRand {
	namespace RNGs { class vRNG; }
	class TestResult {
	public:
		std::string name;
		double raw;//-inf to +inf but concentrated around -10 to +10
		double processed;//varies depending upon type:
		long type;
		double weight;
		static constexpr int TYPE_RAW = 0;
		static constexpr int TYPE_RAW_NORMAL = 1;
		static constexpr int TYPE_BAD_P = 2;
		static constexpr int TYPE_BAD_S = 3;
		static constexpr int TYPE_GOOD_P = 4;
		static constexpr int TYPE_GOOD_S = 5;
		static constexpr int TYPE_PASSFAIL = 6;
		static constexpr int TYPE_UNKNOWN = 7;
		//  TYPE_RAW           there is no processed value
		//  TYPE_RAW_NORMAL    there is no processed value, but treat the raw value as roughly a badly distorted normal distribution
		//  TYPE_BAD_P         a p-value, but probably a VERY low quality p-value
		//  TYPE_BAD_S         same scale as TYPE_GOOD_S, but extremely crude & poor resolution
		//  TYPE_GOOD_P        a relatively trustworthy p-value
		//  TYPE_GOOD_S        a transformed p-value that has better dynamic range... 1 : 0.75, 0 : 0.5, -1 = 0.25, -2 = 0.125, -3 = 0.0625, -0.3 = 0.406126..., etc
		//  TYPE_PASSFAIL      0 means pass, 1 means fail
		//  TYPE_UNKNOWN       unusuable result, visible but no clear meaning

		TestResult(const std::string& name_, double raw_, double processed_, int type_, double weight_) : name(name_), raw(raw_), processed(processed_), type(type_), weight(weight_) {}
		[[nodiscard]] double get_raw() const {return raw;}
		[[nodiscard]] double get_pvalue() const;
		[[nodiscard]] double get_suspicion() const;
		[[nodiscard]] double get_weight() const {return weight;}
		void set_weight(double weight_) {weight = weight_;}

		static double pvalue_to_suspicion(double pvalue);
		static double suspicion_to_pvalue(double suspicion);
		static double normal_to_suspicion(double normal);
	};
	namespace Tests {
		union TestBlock {
			static constexpr int SIZE_L2 = 10;
			static constexpr int SIZE = 1<<SIZE_L2;
			uint8_t  as8 [SIZE  ];
			uint16_t as16[SIZE/2];
			uint32_t as32[SIZE/4];
			uint64_t as64[SIZE/8];
			void fill(RNGs::vRNG* rng, unsigned long numblocks = 1);
		};
		class ListOfTests;
		class TestBaseclass {
		protected:
			uint64_t blocks_tested;
		public:
			virtual void init(PractRand::RNGs::vRNG* known_good);
			virtual void deinit() {}
			virtual ~TestBaseclass()   {}
			[[nodiscard]] virtual std::string get_name() const = 0;

			//1.  Maximum length per test_blocks() call is about 512MB (numblocks==1<<19)
			//2.  Maximum total length from multiple calls varies slightly but is usually
			//       at least 256 TB (numblocks == 1<<48), and often more.
			//3.  If the total length is too short then results may not be produced, or
			//       might be less reliable.
			//4.  You are supposed to make sure that the last REPEATED_BLOCKS blocks from
			//       your previous test_blocks() calls are prepended on to the blocks
			//       array.  Most tests don't care about this, but a few do.  The extra
			//       blocks prepended are to appear at negative indices on the blocks[]
			//       array, and are not counted in numblocks.
			virtual void test_blocks(TestBlock* blocks, int numblocks) = 0;


			virtual void get_results ( std::vector<TestResult>& results ) = 0;

			[[nodiscard]] virtual int get_blocks_to_repeat() const;//this is the number of blocks at negative indeces that test_blocks should be able to access
			//containing duplicates of data from the end of the previous set of blocks passed to test_blocks
			//obviously up to the limit of the number of blocks previously passed in
			//this may not be changed after the call to init()
		protected:
		};
	}//Tests
}//PractRand
