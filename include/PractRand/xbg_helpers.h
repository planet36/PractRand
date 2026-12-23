#pragma once

#include <bit>
#include <cstdint>
#include <vector>

namespace PractRand::Internals::XBG_helpers {
		// Fast-forwarding for xor-based generators (LFSRs and the like), whose state is an
		// array of xbg_length words.  advance_state() moves such an array to the next state in
		// sequence.  The states follow the linear recurrence given by the generator's
		// characteristic polynomial, so skipping n steps comes down to computing x to the nth
		// power modulo that polynomial.  The result is a "distance code", which works for any
		// starting state.

		// Bit i of cp is the coefficient of x^i, and x^(xbg_length * 64) is implied.  This
		// returns false, and cp is not usable, if the states that follow the state 1 don't
		// span the whole state space.
		[[nodiscard]] bool generate_xbg_characteristic_polynomial64x(long xbg_length, void (*advance_state)(uint64_t*), uint64_t* cp);

		void generate_xbg_distance_code64x(long xbg_length, const uint64_t* cp, uint64_t* destination, bool backwards, uint64_t distance_low, uint64_t distance_high = 0);
		// The destination may be the same array as an input in the next two.
		void add_xbg_distance_code64x(long xbg_length, const uint64_t* cp, uint64_t* destination, const uint64_t* dc1, const uint64_t* dc2);
		void multiply_xbg_distance_code64x(long xbg_length, const uint64_t* cp, uint64_t* destination, const uint64_t* dc, uint64_t multiplier_low, uint64_t multiplier_high = 0);
		void fastforward_xbg64x(long xbg_length, uint64_t* state, void (*advance_state)(uint64_t*), const uint64_t* distance_code);

		class BitMatrix {
			/*
				matrix math performed on binary math (aka modulo 2)
				Several uses:
					Binary Rank statistical tests
					state transition functions for Xor-Based Generators can be represented as a BitMatrix - this can be used with exponentiation to skip forward or backwards in a cycle
					deriving "characteristic polynomials" of Xor-Based Generators can be done with a BitMatrix - which can be used to skip forwards/backwards more efficiently
			*/
		public:
			using Word = uint64_t;
		private:
			std::vector<Word> data;
			long w, h, ww;
		public:
			static constexpr int WORD_BITS = sizeof(Word)*8;
			static constexpr int WORD_BITS_MASK = WORD_BITS-1;
			static constexpr int WORD_BITS_L2 = std::countr_zero(sizeof(Word)*8);
			BitMatrix(long w_, long h_);
			void clear_to_zeroes();
			void clear_to_identity();//all zeroes except a diagonal of 1s - contrary to the name, this IS legal to use on non-square matrices
			bool operator==(const BitMatrix& other) const;
			bool operator!=(const BitMatrix& other) const { return !(*this == other); }
			BitMatrix operator*(const BitMatrix& other) const;

			[[nodiscard]] bool bit_read(long x, long y) const { return (data[y*ww + (x >> WORD_BITS_L2)] >> (x & WORD_BITS_MASK)) & 1; }
			void bit_write(long x, long y, bool value) { Word& indexed = data[y*ww + (x >> WORD_BITS_L2)]; Word bit = 1; bit <<= x & WORD_BITS_MASK; Word old = indexed & ~bit; if (value) old |= bit; indexed = old; }
			void bit_clear(long x, long y) { Word& indexed = data[y*ww + (x >> WORD_BITS_L2)]; Word bit = 1; bit <<= x & WORD_BITS_MASK; indexed &= ~bit; }
			void bit_set(long x, long y) { Word& indexed = data[y*ww + (x >> WORD_BITS_L2)]; Word bit = 1; bit <<= x & WORD_BITS_MASK; indexed |= bit; }
			void bit_toggle(long x, long y) { Word& indexed = data[y*ww + (x >> WORD_BITS_L2)]; Word bit = 1; bit <<= x & WORD_BITS_MASK; indexed ^= bit; }

			uint64_t raw64_read(long xw, long y);
			uint32_t raw32_read(long xw, long y);
			uint16_t raw16_read(long xw, long y);
			void raw64_write(long xw, long y, uint64_t value);
			void raw32_write(long xw, long y, uint32_t value);
			void raw16_write(long xw, long y, uint16_t value);
			//void _import64(long x, long y, uint64_t packed_bits);// x must be a multiple of 64
			//void _import32(long x, long y, uint32_t packed_bits);// x must be a multiple of 32
			//void _import16(long x, long y, uint16_t packed_bits);// x must be a multiple of 16
			void _import_words(long offset, const Word* input, long length);
			//void import_partial_row(long x, long y, Word *input, long bits, long bit_offset, bool zeroed=false); // not worth the trouble
			void xor_rows(long destination, long source);
			void xor_rows_skip_start(long destination, long source, long skip_words);
			void clear_rectangle(long min_x, long max_x, long min_y, long max_y);// [min,max]

			long normalize_and_rank();
			long normalize_and_rank_and_report(std::vector<int32_t>& rank_positions);
			long large_normalize_and_rank();
			//void multiply_by_vector(const std::vector<bool>& input, std::vector<bool>& output);
			//void square_multiply_in_place(const BitMatrix& other);
			[[nodiscard]] BitMatrix exponentiation(uint64_t pow) const;
			[[nodiscard]] BitMatrix exponentiation128(uint64_t pow_low, uint64_t pow_high) const;
			[[nodiscard]] BitMatrix exponentiation2totheXminus1(uint64_t X) const;
			void multiply_by_vector(long length_in_bits, const uint64_t* in, uint64_t* out) const;
			void multiply_by_vector(long length_in_bits, const uint32_t* in, uint32_t* out) const;
			void multiply_by_vector(long length_in_bits, const uint16_t* in, uint16_t* out) const;

			[[nodiscard]] bool verify_period_factorization(const std::vector<uint64_t>& factors) const;
			[[nodiscard]] bool verify_period_factorization128(const std::vector<uint64_t>& factors) const;//factors are stored as pairs, the low 64 bits then the high 64 bits
		};
		/*class XorshiftMatrix {
			//matrix representing a state transition function for an RNG that uses only shifts and xors
			std::vector<bool> bits;
			int size;
		public:
			XorshiftMatrix(int size_, bool identity);
			void apply(const std::vector<bool> &input, std::vector<bool> &output);
			XorshiftMatrix operator*(const XorshiftMatrix &other) const;
			bool operator==(const XorshiftMatrix &other) const;
			bool operator!=(const XorshiftMatrix &other) const {return !(*this == other);}
			XorshiftMatrix exponent(uint64_t exponent_value) const;
			XorshiftMatrix exponent2Xminus1(uint64_t X) const;
			bool verify_period_factorization(const std::vector<uint64_t> &factors) const;
			bool get(int in_index, int out_index) const {return bits[in_index + out_index * size];}
			void set(int in_index, int out_index, bool value) {bits[in_index + out_index * size] = value;}
			void toggle(int in_index, int out_index, bool value) {bits[in_index + out_index * size] = !bits[in_index + out_index * size];}
		};*/
}
