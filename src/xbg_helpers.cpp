#include "PractRand/rng_basics.h"
#include "PractRand/xbg_helpers.h"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <vector>


namespace PractRand::Internals::XBG_helpers {
		// Arithmetic on polynomials over GF(2), modulo a polynomial whose leading term is
		// implied.  Bit i of word w is the coefficient of x^(w * 64 + i).
		static void xor64x(long length, const uint64_t* k, uint64_t* value) {
			for (long i = 0; i < length; i++) value[i] ^= k[i];
		}
		static void x2mod64x(long length, const uint64_t* mod, uint64_t* value) {// value *= x
			const bool overflow = value[length - 1] >> 63;
			for (long i = length - 1; i > 0; i--) value[i] = (value[i] << 1) | (value[i - 1] >> 63);
			value[0] <<= 1;
			if (overflow) xor64x(length, mod, value);
		}
		// result may be the same array as a or b
		static void mulmod64x(long length, const uint64_t* mod, const uint64_t* a, const uint64_t* b, uint64_t* result) {
			std::vector<uint64_t> product(length);
			for (long w = length - 1; w >= 0; w--) {
				for (int bit = 63; bit >= 0; bit--) {
					x2mod64x(length, mod, product.data());
					if ((a[w] >> bit) & 1) xor64x(length, b, product.data());
				}
			}
			std::ranges::copy(product, result);
		}
		// result may be the same array as base
		static void expmod64x(long length, const uint64_t* mod, const uint64_t* base, uint64_t* result, uint64_t exponent_low, uint64_t exponent_high) {
			std::vector<uint64_t> power(length);
			power[0] = 1;
			for (const uint64_t word : {exponent_high, exponent_low}) {
				for (int bit = 63; bit >= 0; bit--) {
					mulmod64x(length, mod, power.data(), power.data(), power.data());
					if ((word >> bit) & 1) mulmod64x(length, mod, base, power.data(), power.data());
				}
			}
			std::ranges::copy(power, result);
		}

		bool generate_xbg_characteristic_polynomial64x(long xbg_length, void (*advance_state)(uint64_t*), uint64_t* cp) {
			// Row y holds the state after y steps on the left and a 1 in column y on the
			// right.  The last row's right side is empty.  Once elimination clears its left
			// side, the right side says which earlier states add up to it, and that is the
			// characteristic polynomial.
			const long bits = xbg_length * 64;
			BitMatrix matrix(bits * 2, bits + 1);
			matrix.clear_to_zeroes();
			std::vector<uint64_t> state(xbg_length);
			state[0] = 1;
			for (long y = 0; y <= bits; y++) {
				for (long xw = 0; xw < xbg_length; xw++) matrix.raw64_write(xw, y, state[xw]);
				advance_state(state.data());
			}
			for (long x = 0; x < bits; x++) matrix.bit_set(bits + x, x);

			for (long x = 0; x < bits; x++) {// x is also the number of ranks found so far
				long y = x;
				while (y < bits && !matrix.bit_read(x, y)) y++;
				if (y == bits) return false;
				if (y != x) matrix.xor_rows(x, y);
				for (y = x + 1; y <= bits; y++) {
					if (matrix.bit_read(x, y)) matrix.xor_rows(y, x);
				}
			}

			for (long w = 0; w < xbg_length; w++) cp[w] = matrix.raw64_read(xbg_length + w, bits);
			return true;
		}
		void generate_xbg_distance_code64x(long xbg_length, const uint64_t* cp, uint64_t* destination, bool backwards, uint64_t distance_low, uint64_t distance_high) {
			std::vector<uint64_t> step(xbg_length);// the distance code for a single step
			if (!backwards) {
				step[0] = 2;// x
			}
			else {
				// This is 1/x.  The polynomial's constant term is 1 for any generator that
				// can run backwards, so dividing its other terms by x gives the inverse.
				for (long i = 0; i < xbg_length; i++) {
					const uint64_t next = i + 1 < xbg_length ? cp[i + 1] : 1;
					step[i] = (cp[i] >> 1) | (next << 63);
				}
			}
			expmod64x(xbg_length, cp, step.data(), destination, distance_low, distance_high);
		}
		void add_xbg_distance_code64x(long xbg_length, const uint64_t* cp, uint64_t* destination, const uint64_t* dc1, const uint64_t* dc2) {
			mulmod64x(xbg_length, cp, dc1, dc2, destination);
		}
		void multiply_xbg_distance_code64x(long xbg_length, const uint64_t* cp, uint64_t* destination, const uint64_t* dc, uint64_t multiplier_low, uint64_t multiplier_high) {
			expmod64x(xbg_length, cp, dc, destination, multiplier_low, multiplier_high);
		}
		void fastforward_xbg64x(long xbg_length, uint64_t* state, void (*advance_state)(uint64_t*), const uint64_t* distance_code) {
			std::vector<uint64_t> sum(xbg_length);
			for (long w = 0; w < xbg_length; w++) {
				for (int bit = 0; bit < 64; bit++) {
					if ((distance_code[w] >> bit) & 1) xor64x(xbg_length, state, sum.data());
					advance_state(state);
				}
			}
			std::ranges::copy(sum, state);
		}

		/*XorshiftMatrix::XorshiftMatrix( int size_, bool identity ) {
			size = size_;
			bits.resize(size * size, false);
			if (identity) for (int i = 0; i < size; i++) set(i,i,true);
		}
		void XorshiftMatrix::apply(const std::vector<bool> &input, std::vector<bool> &output) {
			if (input.size() != size) issue_error();
			output.resize(size);
			for (int i = 0; i < size; i++) {
				bool r = false;
				for (int j = 0; j < size; j++) r ^= input[j] & get(j, i);
				output[i] = r;
			}
		}
		bool XorshiftMatrix::operator==(const XorshiftMatrix &other) const {
			return size == other.size && bits == other.bits;
		}
		XorshiftMatrix XorshiftMatrix::operator*(const XorshiftMatrix &other) const {
			XorshiftMatrix rv(size, false);
			if (other.size != size) issue_error();
			for (int i = 0; i < size; i++) {
				for (int j = 0; j < size; j++) {
					bool r = false;
					for (int k = 0; k < size; k++) {
						r ^= get(j, k) & other.get(k,i);
					}
					rv.set(j, i, r);
				}
			}
			return rv;
		}
		XorshiftMatrix XorshiftMatrix::exponent(uint64_t exponent_value) const {
			XorshiftMatrix rv(size, true), tmp(*this);
			if (!exponent_value) return rv;
			while (true) {
				if (exponent_value & 1) rv = rv * tmp;
				exponent_value >>= 1;
				if (!exponent_value) break;
				tmp = tmp * tmp;
			}
			return rv;
		}
		XorshiftMatrix XorshiftMatrix::exponent2Xminus1(uint64_t x) const {
			//exponent(2**X-1), X may be >=64
			XorshiftMatrix rv(size, true);
			while (x) {
				rv = rv * rv * *this;
				x--;
			}
			return rv;
		}
		bool XorshiftMatrix::verify_period_factorization(const std::vector<uint64_t> &factors) const {
			for (size_t i = 0; i < factors.size(); i++) {
				XorshiftMatrix tmp = *this;
				for (size_t j = 0; j < factors.size(); j++) {
					if (i != j) tmp = tmp.exponent(factors[j]);
				}
				bool is_identity = (tmp * *this) == *this;
				if (is_identity != (i == factors.size())) return false;
			}
			return true;
		}*/

		BitMatrix::BitMatrix(long w_, long h_) : w(w_), h(h_), ww((w_ + WORD_BITS_MASK) >> WORD_BITS_L2) {
			data.resize(ww*h, 0);
		}
		void BitMatrix::clear_to_zeroes() {
			for (auto& word : data) word = 0;
		}
		void BitMatrix::clear_to_identity() {
			clear_to_zeroes();
			long min = w > h ? h : w;
			for (long i = 0; i < min; i++) bit_set(i, i);
		}
		bool BitMatrix::operator==(const BitMatrix& other) const {
			return w == other.w && h == other.h && data == other.data;
		}
		uint64_t BitMatrix::raw64_read(long xw, long y) {
			uint64_t rv{};
			if constexpr (sizeof(rv) == sizeof(Word)) {
				rv = data[y * ww + xw];
			}
			else if constexpr (sizeof(rv) > sizeof(Word)) {
				constexpr int L2DIFF = std::countr_zero(sizeof(rv)) - std::countr_zero(sizeof(Word));
				constexpr int RATIO = 1 << (L2DIFF > 0 ? L2DIFF : 0); // it's just 1<<L2DIFF, the extra stuff is there to silence compiler complaints when this codepath is inactive
				xw <<= L2DIFF;
				rv = data[y * ww + xw + RATIO - 1];
				for (int i = (1 << L2DIFF) - 2; i >= 0; i--) rv = (rv << (8 * sizeof(Word))) | data[y * ww + xw + i];
			}
			else if constexpr (sizeof(rv) < sizeof(Word)) {
				constexpr int L2DIFF = std::countr_zero(sizeof(Word)) - std::countr_zero(sizeof(rv));
				constexpr int RATIO = 1 << L2DIFF;
				rv = data[y*ww + (xw >> L2DIFF)] >> ((xw & (RATIO - 1)) << (3 + std::countr_zero(sizeof(rv))));
			}
			return rv;
		}
		uint32_t BitMatrix::raw32_read(long xw, long y) {
			uint32_t rv{};
			if constexpr (sizeof(rv) == sizeof(Word)) {
				rv = data[y * ww + xw];
			}
			else if constexpr (sizeof(rv) > sizeof(Word)) {
				constexpr int L2DIFF = std::countr_zero(sizeof(rv)) - std::countr_zero(sizeof(Word));
				constexpr int RATIO = 1 << (L2DIFF > 0 ? L2DIFF : 0); // it's just 1<<L2DIFF, the extra stuff is there to silence compiler complaints when this codepath is inactive
				xw <<= L2DIFF;
				rv = data[y * ww + xw + RATIO - 1];
				for (int i = (1 << L2DIFF) - 2; i >= 0; i--) rv = (rv << (8 * sizeof(Word))) | data[y * ww + xw + i];
			}
			else if constexpr (sizeof(rv) < sizeof(Word)) {
				constexpr int L2DIFF = std::countr_zero(sizeof(Word)) - std::countr_zero(sizeof(rv));
				constexpr int RATIO = 1 << L2DIFF;
				rv = data[y*ww + (xw >> L2DIFF)] >> ((xw & (RATIO - 1)) << (3 + std::countr_zero(sizeof(rv))));
			}
			return rv;
		}
		uint16_t BitMatrix::raw16_read(long xw, long y) {
			uint16_t rv{};
			if constexpr (sizeof(rv) == sizeof(Word)) {
				rv = data[y * ww + xw];
			}
			else if constexpr (sizeof(rv) > sizeof(Word)) {
				constexpr int L2DIFF = std::countr_zero(sizeof(rv)) - std::countr_zero(sizeof(Word));
				constexpr int RATIO = 1 << (L2DIFF > 0 ? L2DIFF : 0); // it's just 1<<L2DIFF, the extra stuff is there to silence compiler complaints when this codepath is inactive
				xw <<= L2DIFF;
				rv = data[y * ww + xw + RATIO - 1];
				for (int i = (1 << L2DIFF) - 2; i >= 0; i--) rv = (rv << (8 * sizeof(Word))) | data[y * ww + xw + i];
			}
			else if constexpr (sizeof(rv) < sizeof(Word)) {
				constexpr int L2DIFF = std::countr_zero(sizeof(Word)) - std::countr_zero(sizeof(rv));
				constexpr int RATIO = 1 << L2DIFF;
				rv = data[y*ww + (xw >> L2DIFF)] >> ((xw & (RATIO - 1)) << (3 + std::countr_zero(sizeof(rv))));
			}
			return rv;
		}
		void BitMatrix::raw64_write(long xw, long y, uint64_t value) {
			if constexpr (sizeof(value) == sizeof(Word)) {
				data[y * ww + xw] = value;
			}
			else if constexpr (sizeof(value) > sizeof(Word)) {
				constexpr int L2DIFF = std::countr_zero(sizeof(value)) - std::countr_zero(sizeof(Word));
				constexpr int RATIO = 1 << (L2DIFF > 0 ? L2DIFF : 0); // it's just 1<<L2DIFF, the extra stuff is there to silence compiler complaints when this codepath is inactive
				xw <<= L2DIFF;
				int shift = 0;
				data[y * ww + xw + 0] = Word(value >> shift);
				for (int i = 1; i < RATIO; i++) {
					shift += 8 * sizeof(Word);
					data[y * ww + xw + i] = Word(value >> shift);
				}
			}
			else if constexpr (sizeof(value) < sizeof(Word)) {
				constexpr int L2DIFF = std::countr_zero(sizeof(value)) - std::countr_zero(sizeof(Word));
				constexpr int RATIO = 1 << L2DIFF;
				constexpr int SHIFT_SHIFT = 3 + std::countr_zero(sizeof(value));
				const Word mask = (Word(1) << SHIFT_SHIFT) - 1;
				long shift = (xw & (RATIO - 1)) << SHIFT_SHIFT;
				data[y * ww + (xw >> L2DIFF)] &= ~(mask << shift);
				data[y * ww + (xw >> L2DIFF)] |= Word(value) << shift;
			}
		}
		void BitMatrix::raw32_write(long xw, long y, uint32_t value) {
			if constexpr (sizeof(value) == sizeof(Word)) {
				data[y * ww + xw] = value;
			}
			else if constexpr (sizeof(value) > sizeof(Word)) {
				constexpr int L2DIFF = std::countr_zero(sizeof(value)) - std::countr_zero(sizeof(Word));
				constexpr int RATIO = 1 << (L2DIFF > 0 ? L2DIFF : 0); // it's just 1<<L2DIFF, the extra stuff is there to silence compiler complaints when this codepath is inactive
				xw <<= L2DIFF;
				int shift = 0;
				data[y * ww + xw + 0] = Word(value >> shift);
				for (int i = 1; i < RATIO; i++) {
					shift += 8 * sizeof(Word);
					data[y * ww + xw + i] = Word(value >> shift);
				}
			}
			else if constexpr (sizeof(value) < sizeof(Word)) {
				constexpr int L2DIFF = std::countr_zero(sizeof(Word)) - std::countr_zero(sizeof(value));
				constexpr int RATIO = 1 << L2DIFF;
				constexpr int SHIFT_SHIFT = 3 + std::countr_zero(sizeof(value));
				const Word mask = (Word(1) << SHIFT_SHIFT) - 1;
				long shift = (xw & (RATIO - 1)) << SHIFT_SHIFT;
				data[y * ww + (xw >> L2DIFF)] &= ~(mask << shift);
				data[y * ww + (xw >> L2DIFF)] |= Word(value) << shift;
			}
		}
		void BitMatrix::raw16_write(long xw, long y, uint16_t value) {
			if constexpr (sizeof(value) == sizeof(Word)) {
				data[y * ww + xw] = value;
			}
			else if constexpr (sizeof(value) > sizeof(Word)) {
				constexpr int L2DIFF = std::countr_zero(sizeof(value)) - std::countr_zero(sizeof(Word));
				constexpr int RATIO = 1 << (L2DIFF > 0 ? L2DIFF : 0); // it's just 1<<L2DIFF, the extra stuff is there to silence compiler complaints when this codepath is inactive
				xw <<= L2DIFF;
				int shift = 0;
				data[y * ww + xw + 0] = Word(value >> shift);
				for (int i = 1; i < RATIO; i++) {
					shift += 8 * sizeof(Word);
					data[y * ww + xw + i] = Word(value >> shift);
				}
			}
			else if constexpr (sizeof(value) < sizeof(Word)) {
				constexpr int L2DIFF = std::countr_zero(sizeof(Word)) - std::countr_zero(sizeof(value));
				constexpr int RATIO = 1 << L2DIFF;
				constexpr int SHIFT_SHIFT = 3 + std::countr_zero(sizeof(value));
				const Word mask = (Word(1) << SHIFT_SHIFT) - 1;
				long shift = (xw & (RATIO - 1)) << SHIFT_SHIFT;
				data[y * ww + (xw >> L2DIFF)] &= ~(mask << shift);
				data[y * ww + (xw >> L2DIFF)] |= Word(value) << shift;
			}
		}
		/*void BitMatrix::_import64(long x, long y, uint64_t packed_bits) {
			if (sizeof(packed_bits) == sizeof(Word)) {
				data[y * ww + (x >> WORD_BITS_L2)] = Word(packed_bits);
			}
			else if (sizeof(packed_bits) < sizeof(Word)) {
				// must be a power of 2
				constexpr int RATIO = sizeof(Word) / sizeof(packed_bits);
				constexpr int NUM_PACKED_BITS_L2 = sizeof(packed_bits)* 8 == 128 ? 7 : (sizeof(packed_bits)* 8 == 64 ? 6 : (sizeof(packed_bits)* 8 == 32 ? 5 : (sizeof(packed_bits)* 8 == 16 ? 4 : (sizeof(packed_bits)* 8 == 8 ? 3 : -1))));
				int shift = (x & (RATIO - 1)) << NUM_PACKED_BITS_L2;
				data[y * ww + (x >> WORD_BITS_L2)] |= Word(packed_bits) << shift;
			}
			else {
				data[y * ww + (x >> WORD_BITS_L2)] = Word(packed_bits);
				packed_bits >>= 8 * sizeof(Word);
				for (int i = 1; i < sizeof(packed_bits) / sizeof(Word); i++) {
					data[y * ww + (x >> WORD_BITS_L2) + 1] = Word(packed_bits);
				}
			}
		}
		void BitMatrix::_import32(long x, long y, uint32_t packed_bits) {
			if (sizeof(packed_bits) == sizeof(Word)) {
				data[y * ww + (x >> WORD_BITS_L2)] = Word(packed_bits);
			}
			else if (sizeof(packed_bits) < sizeof(Word)) {
				// must be a power of 2
				constexpr int RATIO = sizeof(Word) / sizeof(packed_bits);
				constexpr int NUM_PACKED_BITS_L2 = sizeof(packed_bits)* 8 == 128 ? 7 : (sizeof(packed_bits)* 8 == 64 ? 6 : (sizeof(packed_bits)* 8 == 32 ? 5 : (sizeof(packed_bits)* 8 == 16 ? 4 : (sizeof(packed_bits)* 8 == 8 ? 3 : -1))));
				int shift = (x & (RATIO - 1)) << NUM_PACKED_BITS_L2;
				data[y * ww + (x >> WORD_BITS_L2)] |= Word(packed_bits) << shift;
			}
			else {
				data[y * ww + (x >> WORD_BITS_L2)] = Word(packed_bits);
				packed_bits >>= 8 * sizeof(Word);
				for (int i = 1; i < sizeof(packed_bits) / sizeof(Word); i++) {
					data[y * ww + (x >> WORD_BITS_L2) + 1] = Word(packed_bits);
				}
			}
		}
		void BitMatrix::_import16(long x, long y, uint16_t packed_bits) {
			if (sizeof(packed_bits) == sizeof(Word)) {
				data[y * ww + (x >> WORD_BITS_L2)] = Word(packed_bits);
			}
			else if (sizeof(packed_bits) < sizeof(Word)) {
				// must be a power of 2
				constexpr int RATIO = sizeof(Word) / sizeof(packed_bits);
				constexpr int NUM_PACKED_BITS_L2 = sizeof(packed_bits)* 8 == 128 ? 7 : (sizeof(packed_bits)* 8 == 64 ? 6 : (sizeof(packed_bits)* 8 == 32 ? 5 : (sizeof(packed_bits)* 8 == 16 ? 4 : (sizeof(packed_bits)* 8 == 8 ? 3 : -1))));
				int shift = (x & (RATIO - 1)) << NUM_PACKED_BITS_L2;
				data[y * ww + (x >> WORD_BITS_L2)] |= Word(packed_bits) << shift;
			}
			else {
				data[y * ww + (x >> WORD_BITS_L2)] = Word(packed_bits);
				packed_bits >>= 8 * sizeof(Word);
				for (int i = 1; i < sizeof(packed_bits) / sizeof(Word); i++) {
					data[y * ww + (x >> WORD_BITS_L2) + 1] = Word(packed_bits);
				}
			}
		}*/
		void BitMatrix::_import_words(long offset, const Word* input, long length) {
			for (long i = 0; i < length; i++) data[offset + i] = input[i];
		}
#if 0
		void BitMatrix::import_partial_row(long x, long y, Word* input, long bits, long bit_offset, bool zeroed) {
			//49 seconds
			//added zeroed
			//46 seconds
			//added shifts
			Word* dest = &data[y*ww + (x >> WORD_BITS_L2)];
			if (false) {
				/*	//clear partial words at begining & end of region
				long end = x + bits;
				Word start_mask = (Word(1) << (x & WORD_BITS_MASK)) - 1;
				Word end_mask = ~(~Word(0) >> (((end-1) & WORD_BITS_MASK) ^ WORD_BITS_MASK));
				int end_word = end >> WORD_BITS;
				if (!zeroed) {
				clear_rectangle(x, x+bits, y, y+1);
				//dest[0] &= start_mask;
				//dest[end_word] &= end_mask;
				}
				long start_word = x >> WORD_BITS_L2;
				long end_word = (end-1) >> WORD_BITS_L2;
				long out_offset = x & WORD_BITS_MASK;
				input -= start_word;
				if (bit_offset == out_offset) {
				if (start_word == end_word) data[start_word] |= input[start_word] & ~(start_mask & end_mask);
				else {
				data[start_word] |= input[start_word] & ~start_mask;
				for (long xw = start_word+1; xw < end_word; xw++) {
				data[xw] = input[xw];
				}
				data[end_word] |= input[end_word] & ~end_mask;
				}
				}
				else {
				long bit_delta = (bit_offset - out_offset) & WORD_BITS_MASK;
				long iww =
				for (long iw = 1; iw < ; xw++) {
				;
				if (start_word == end_word) {
				}
				else {
				data[start_word] |= (input[xw] >> bit_offset) & ~start_mask;
				for (long xw = start_word+1; xw < end_word; xw++) {
				data[xw] = (input[xw] >> bit_delta) | (input[xw+1] << (WORD_BITS-bit_delta));
				}
				}
				}*/
			}
			//else if (!bit_offset &&
			else {
				if (!zeroed) clear_rectangle(x, x + bits, y, y + 1);
				for (long i = 0; i < bits; i++) {
					long a = i + bit_offset;
					bool value = (input[a >> WORD_BITS_L2] >> (a & WORD_BITS_MASK)) & 1;
					long b = i + (x & WORD_BITS_MASK);
					dest[b >> WORD_BITS_L2] |= Word(value) << (b & WORD_BITS_MASK);
				}
			}
		}
#endif
		void BitMatrix::xor_rows(long destination, long source) {
			long base1 = ww * destination;
			long base2 = ww * source;
			for (long i = 0; i < ww; i++) data[base1+i] ^= data[base2+i];
		}
		void BitMatrix::xor_rows_skip_start(long destination, long source, long skip) {
			long base1 = ww * destination;
			long base2 = ww * source;
			for (long i = skip; i < ww; i++) data[base1+i] ^= data[base2+i];
		}
		void BitMatrix::clear_rectangle(long min_x, long max_x, long min_y, long max_y) {
			long start_word = min_x >> WORD_BITS_L2;
			long end_word = (max_x-1) >> WORD_BITS_L2;
			Word start_mask = (Word(1) << (min_x & WORD_BITS_MASK)) - 1;
			Word end_mask = ~(~Word(0) >> (((max_x-1) & WORD_BITS_MASK) ^ WORD_BITS_MASK));
			if (start_word == end_word) {
				Word mask = start_mask | end_mask;
				for (long y = min_y; y < max_y; y++) data[y*ww+start_word] &= mask;
				return;
			}
			for (long y = min_y; y < max_y; y++) data[y*ww+start_word] &= start_mask;
			for (long x = start_word + 1; x < end_word; x++) {
				for (long y = min_y; y < max_y; y++) data[y*ww+start_word] = 0;
			}
			for (long y = min_y; y < max_y; y++) data[y*ww+end_word] &= end_mask;
		}
		long BitMatrix::normalize_and_rank() {
			long ranks_found = 0;
			for (long x = 0; x < w; x++) {
				if (bit_read(x, ranks_found)) {//row already in correct position
					for (long y = ranks_found+1; y < h; y++) if (bit_read(x,y)) xor_rows(y, ranks_found);
					ranks_found++;
				}
				else {
					long y = ranks_found+1;
					while (y < h && !bit_read(x, y)) y++;
					if (y != h) {
						xor_rows(ranks_found, y);
						xor_rows(y, ranks_found);
						for (++y; y < h; y++) if (bit_read(x,y)) xor_rows(y, ranks_found);
						ranks_found++;
					}
					else {}//skipped rank
				}
			}
			return ranks_found;
		}
		long BitMatrix::large_normalize_and_rank() {
			long ranks_found = 0;

			//trying to minimize sweeps through memory... but not minimize actual math
			//(minimizing math costs too much)
			constexpr int STEP = 24;//rows at once
			//--: 306, 4: 263, 8: 249, 16: 246, 64: 239, 256: 237
			//with "shortened" added it's now... 1: 241, 4: 205, 8: 199, 16: 197, 24: 188, 256: 183
			long last_ranks_found = 0;
			std::vector<long> rank_x;//tells us the first bit of each deferred rank in the range [last_ranks_found,ranks_found)
			long virtual_h = STEP;//rows up to (but not including) virtual_h have already been partially normalized up to ranks_found
			if (virtual_h > h) virtual_h = h;

			//Word *base = &data[0];
			for (long x = 0; x < w; x++) {
				long shortened = last_ranks_found >> WORD_BITS_L2;
				if (ranks_found >= virtual_h) {//time for a sweep
					//because too many unused ranks built up
					for (long y = virtual_h; y < h; y++) {
						for (long rank = last_ranks_found; rank < ranks_found; rank++) {
							long x2 = rank_x[rank-last_ranks_found];
							//if (bit_read(x2,y)) xor_rows(y, rank);
							//if (bit_read(x2,y)) for (long i = shortened; i < ww; i++) base[y*ww+i] ^= base[rank*ww+i];
							if (bit_read(x2,y)) xor_rows_skip_start(y, rank, shortened);
						}
					}
					last_ranks_found = ranks_found;
					rank_x.clear();
					virtual_h = x + STEP;
					if (virtual_h > h) virtual_h = h;
				}
				if (bit_read(x, ranks_found)) {//row already in correct position
					for (long y = ranks_found+1; y < virtual_h; y++) if (bit_read(x,y)) xor_rows_skip_start(y, ranks_found, shortened);
					rank_x.push_back(x);
					ranks_found++;
				}
				else {
					long y = ranks_found+1;
					while (y < virtual_h && !bit_read(x, y)) y++;
					if (y == virtual_h) {
						if (last_ranks_found != ranks_found) {//time for a sweep
							//because we need to search past the end of the stuff that is usable atm
							for (long y_ = virtual_h; y_ < h; y_++) {
								for (long rank = last_ranks_found; rank < ranks_found; rank++) {
									long x2 = rank_x[rank-last_ranks_found];
									if (bit_read(x2,y_)) xor_rows_skip_start(y_, rank, shortened);
								}
							}
							last_ranks_found = ranks_found;
							rank_x.clear();
							virtual_h = x + STEP;
							if (virtual_h > h) virtual_h = h;
						}
						while (y < h && !bit_read(x, y)) y++;//it's now safe to search past virtual_h, because the buffer is clear
					}
					if (y != h) {
						//long rfww = ranks_found * ww;
						xor_rows_skip_start(ranks_found, y, shortened);
						//for (long i = shortened; i < ww; i++) base[rfww+i] ^= base[y*ww+i];
						xor_rows_skip_start(y, ranks_found, shortened);
						//for (long i = shortened; i < ww; i++) base[y*ww+i] ^= base[rfww+i];
						for (++y; y < virtual_h; y++) if (bit_read(x,y)) xor_rows_skip_start(y, ranks_found, shortened);
						//for (++y; y < virtual_h; y++) if (bit_read(x,y)) for (long i = shortened; i < ww; i++) base[y*ww+i] ^= base[ranks_found*ww+i];
						rank_x.push_back(x);
						ranks_found++;
					}
					else {}//skipped rank
				}
			}
			return ranks_found;
		}
		BitMatrix BitMatrix::operator*(const BitMatrix& other) const {
			BitMatrix rv(other.w, this->h);
			if (other.h != this->w) issue_error("BitMatrix::operator* - matrix sizes incompatible");
			rv.clear_to_zeroes();

			for (long y = 0; y < rv.h; y++) {
				for (long x = 0; x < rv.w; x++) {
					bool r = false;
					for (long k = 0; k < this->w; k++) {
						r ^= bit_read(k, y) && other.bit_read(x, k);
					}
					rv.bit_write(x, y, r);
				}
			}
			return rv;
		}
		BitMatrix BitMatrix::exponentiation(uint64_t pow) const {
			if (w != h) issue_error("BitMatrix::exponentiation only supported on square matrices");
			BitMatrix rv(w, h);
			rv.clear_to_identity();
			if (!pow) return rv;
			BitMatrix tmp = *this;
			while (true) {
				if (pow & 1) rv = rv * tmp;
				pow >>= 1;
				if (!pow) break;
				tmp = tmp * tmp;
			}
			return rv;
		}
		BitMatrix BitMatrix::exponentiation128(uint64_t pow_low, uint64_t pow_high) const {
			if (w != h) issue_error("BitMatrix::exponentiation128 only supported on square matrices");
			BitMatrix rv(w, h);
			rv.clear_to_identity();
			if (!pow_low && !pow_high) return rv;
			BitMatrix tmp = *this;
			while (true) {
				if (pow_low & 1) rv = rv * tmp;
				pow_low >>= 1;
				pow_low |= pow_high << 63;
				pow_high >>= 1;
				if (!pow_low && !pow_high) break;
				tmp = tmp * tmp;
			}
			return rv;
		}
		BitMatrix BitMatrix::exponentiation2totheXminus1(uint64_t X) const {
			//exponent(2**X-1), X may be >=64
			if (w != h) issue_error("BitMatrix::exponentiation2totheXminus1 only supported on square matrices");
			BitMatrix rv(w, h);
			rv.clear_to_identity();
			while (X) {
				rv = rv * rv * *this;
				X--;
			}
			return rv;
		}
		void BitMatrix::multiply_by_vector(long length_in_bits, const uint64_t* in, uint64_t* out) const {
			if (length_in_bits > w || length_in_bits > h) issue_error();
			using OutWord = uint64_t;
			constexpr int INTERFACE_WORD_BITS = sizeof(OutWord)* 8;
			constexpr int INTERFACE_WORD_BITS_L2 = 6;
			static_assert((1 << INTERFACE_WORD_BITS_L2) == INTERFACE_WORD_BITS && sizeof(OutWord) == sizeof(*in));
			long hw = (length_in_bits + (INTERFACE_WORD_BITS - 1)) >> INTERFACE_WORD_BITS_L2;
			for (long y = 0; y < hw; y++) out[y] = 0;
			for (long y = 0; y < length_in_bits; y++) {
				bool r = false;
				for (long x = 0; x < length_in_bits; x++) r ^= ((in[x >> INTERFACE_WORD_BITS_L2] >> (x & (INTERFACE_WORD_BITS - 1))) & 1) & bit_read(x, y);
				out[y >> INTERFACE_WORD_BITS_L2] |= OutWord(r ? 1 : 0) << (y & (INTERFACE_WORD_BITS - 1));
			}
		}
		void BitMatrix::multiply_by_vector(long length_in_bits, const uint32_t* in, uint32_t* out) const {
			if (length_in_bits > w || length_in_bits > h) issue_error();
			using OutWord = uint32_t;
			constexpr int INTERFACE_WORD_BITS = sizeof(OutWord)* 8;
			constexpr int INTERFACE_WORD_BITS_L2 = 5;
			static_assert((1 << INTERFACE_WORD_BITS_L2) == INTERFACE_WORD_BITS && sizeof(OutWord) == sizeof(*in));
			long hw = (length_in_bits + (INTERFACE_WORD_BITS - 1)) >> INTERFACE_WORD_BITS_L2;
			for (long y = 0; y < hw; y++) out[y] = 0;
			for (long y = 0; y < length_in_bits; y++) {
				bool r = false;
				for (long x = 0; x < length_in_bits; x++) r ^= ((in[x >> INTERFACE_WORD_BITS_L2] >> (x & (INTERFACE_WORD_BITS - 1))) & 1) & bit_read(x, y);
				out[y >> INTERFACE_WORD_BITS_L2] |= OutWord(r ? 1 : 0) << (y & (INTERFACE_WORD_BITS - 1));
			}
		}
		void BitMatrix::multiply_by_vector(long length_in_bits, const uint16_t* in, uint16_t* out) const {
			if (length_in_bits > w || length_in_bits > h) issue_error();
			using OutWord = uint16_t;
			constexpr int INTERFACE_WORD_BITS = sizeof(OutWord)* 8;
			constexpr int INTERFACE_WORD_BITS_L2 = 4;
			static_assert((1 << INTERFACE_WORD_BITS_L2) == INTERFACE_WORD_BITS && sizeof(OutWord) == sizeof(*in));
			long hw = (length_in_bits + (INTERFACE_WORD_BITS - 1)) >> INTERFACE_WORD_BITS_L2;
			for (long y = 0; y < hw; y++) out[y] = 0;
			for (long y = 0; y < length_in_bits; y++) {
				bool r = false;
				for (long x = 0; x < length_in_bits; x++) r ^= ((in[x >> INTERFACE_WORD_BITS_L2] >> (x & (INTERFACE_WORD_BITS - 1))) & 1) & bit_read(x, y);
				out[y >> INTERFACE_WORD_BITS_L2] |= OutWord(r ? 1 : 0) << (y & (INTERFACE_WORD_BITS - 1));
			}
		}
		bool BitMatrix::verify_period_factorization(const std::vector<uint64_t>& factors) const {
			// we test that identity is reached if we use all factors
			// we test that identity is *not* reached if we skip any single factor
			// provided that all factors are prime, this is sufficient to guarantee that cycle length is equal to the product of all factors
			if (w != h) issue_error("BitMatrix::verify_period_factorization - only supported on square matrices");
			BitMatrix identity(w, h);
			identity.clear_to_identity();
			for (long i = -1; i < std::ssize(factors); i++) {
				BitMatrix tmp = *this;
				for (long j = 0; j < std::ssize(factors); j++) {
					if (i != j) tmp = tmp.exponentiation(factors[j]);
				}
				bool is_identity = tmp == identity;
				if (is_identity != (i < 0)) return false;
			}
			return true;
		}
		bool BitMatrix::verify_period_factorization128(const std::vector<uint64_t>& factors) const {
			//factors are stored as pairs, the low 64 bits then the high 64 bits
			if (w != h) issue_error("BitMatrix::verify_period_factorization128 - only supported on square matrices");
			BitMatrix identity(w, h);
			identity.clear_to_identity();
			const long num_factors = std::ssize(factors) / 2;
			for (long i = -1; i < num_factors; i++) {
				BitMatrix tmp = *this;
				for (long j = 0; j < num_factors; j++) {
					if (i != j) tmp = tmp.exponentiation128(factors[j * 2 + 0], factors[j * 2 + 1]);
				}
				bool is_identity = tmp == identity;
				if (is_identity != (i < 0)) return false;
			}
			return true;
		}
}
