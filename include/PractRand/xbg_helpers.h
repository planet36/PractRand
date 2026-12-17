#pragma once

namespace PractRand::Internals::XBG_helpers {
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
