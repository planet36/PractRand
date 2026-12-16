#pragma once

/*
RNGs in the mediocre directory are not intended for real world use
only for research; as such they may get pretty sloppy in some areas

This set is of RNGs that:
1. use an array with dynamic access patterns
2. don't use complex flow control or advanced math functions (sin/cos, log/exp, etc)
3. are likely to have detectable bias
*/

namespace PractRand {
	namespace RNGs {
		namespace Polymorphic {
			namespace NotRecommended {
				//the classic cryptographic RNG
				class rc4 : public vRNG8 {
				protected:
					uint8_t arr[256];
					uint8_t a, b;
				public:
					uint8_t raw8();
					std::string get_name() const;
					//void seed (uint64_t s);
					void walk_state(StateWalkingObject *);
				};

				//weaker variant of the classic cryptographic RNG
				//(same state transitions, different output)
				class rc4_weakenedA : public rc4 {
				public:
					uint8_t raw8();
					std::string get_name() const;
				};
				class rc4_weakenedB : public rc4 {
				public:
					uint8_t raw8();
					std::string get_name() const;
				};
				class rc4_weakenedC : public rc4 {
				public:
					uint8_t raw8();
					std::string get_name() const;
				};
				class rc4_weakenedD : public rc4 {
				public:
					uint8_t raw8();
					std::string get_name() const;
				};


				//based upon the IBAA algorithm by Robert Jenkins
				//but reduced strength via smaller integers and smaller table sizes
				class ibaa8x : public vRNG8 {
					int table_size_L2;
					uint8_t *table;
					uint8_t a, b, left;
				public:
					uint8_t raw8();
					std::string get_name() const;
					void walk_state(StateWalkingObject *);
					ibaa8x(int table_size_L2_);
					~ibaa8x();
				};
				class ibaa16x : public vRNG16 {
					int table_size_L2;
					uint16_t *table;
					uint16_t a, b, left;
				public:
					uint16_t raw16();
					std::string get_name() const;
					void walk_state(StateWalkingObject *);
					ibaa16x(int table_size_L2_);
					~ibaa16x();
				};
				class ibaa32x : public vRNG32 {
					int table_size_L2;
					uint32_t *table;
					uint32_t a, b, left;
				public:
					uint32_t raw32();
					std::string get_name() const;
					void walk_state(StateWalkingObject *);
					ibaa32x(int table_size_L2_);
					~ibaa32x();
				};
				//based upon the ISAAC algorithm by Robert Jenkins
				//but adapted slightly to permit smaller minimum table sizes
				class isaac32x : public vRNG32 {
					int table_size_L2;
					uint32_t *table;
					uint32_t a, b, c, left;
				public:
					uint32_t raw32();
					std::string get_name() const;
					void walk_state(StateWalkingObject *);
					isaac32x(int table_size_L2_);
					~isaac32x();
				};
				//as isaac32x, but adapted to use 16 bit integers instead of 32
				class isaac16x : public vRNG16 {
					int table_size_L2;
					uint16_t *table;
					uint16_t a, b, c, left;
				public:
					uint16_t raw16();
					std::string get_name() const;
					void walk_state(StateWalkingObject *);
					isaac16x(int table_size_L2_);
					~isaac16x();
				};
				class efiix8x : public vRNG8 {
					//average cycle length, in bytes: 2**(4 * W - 2), where W=(4 + iteration_table_size + indirection_table_size)
					int iteration_table_size_m1;
					int indirection_table_size_m1;
					uint8_t *iteration_table;
					uint8_t *indirection_table;
					uint8_t a, b, c, i;
				public:
					uint8_t raw8();
					void walk_state(StateWalkingObject *);
					std::string get_name() const;
					efiix8x(int iteration_table_size_L2, int indirection_table_size_L2);
					~efiix8x();
				};
				//efiix algorithm, shrunk down to operate on 4 bit integers (reports itself as an 8 bit PRNG)
				class efiix4x : public vRNG8 {
					//average cycle length, in bytes: 2**(4 * W - 2), where W=(4 + iteration_table_size + indirection_table_size)
					int iteration_table_size_m1;
					int indirection_table_size_m1;
					uint8_t *iteration_table;
					uint8_t *indirection_table;
					uint8_t a, b, c;
					uint32_t i;
					uint8_t raw4();
					static uint8_t rotate4(uint8_t value, int bits);
				public:
					uint8_t raw8();
					void walk_state(StateWalkingObject *);
					std::string get_name() const;
					int get_native_output_size() const;
					efiix4x(int iteration_table_size_L2, int indirection_table_size_L2);
					~efiix4x();
				};

				//generic indirection-based PRNGs, just for testing test suites
				class genindA : public vRNG16 {
					// 4:25, 5:27, 6:32, 7:38, 8:41, 9:46
					uint16_t *table;
					uint16_t a, i;
					int table_size_mask;
					int shift;
				public:
					genindA(int size_L2);
					~genindA();
					uint16_t raw16();
					void walk_state(StateWalkingObject *);
					std::string get_name() const;
				};
				class genindB : public vRNG16 {
					//efiix-style, single pool, irreversible
					// 0*:34, 1:30, 2:34, 3:39, 4:42
					int shift;
					int table_size_mask;
					uint16_t *table;
					uint16_t a, b, i;
				public:
					genindB(int size_L2);
					~genindB();
					uint16_t raw16();
					void walk_state(StateWalkingObject *);
					std::string get_name() const;
				};
				class genindC : public vRNG16 {
					//split pool, bits fed in to the accumulator is limited to tsL2 per output
					// 1*:23, 2:31, 3:36, 4:42
					uint16_t *table;
					int16_t left;
					uint16_t a;
					int table_size_L2;
				public:
					uint16_t raw16() {
						if (left >= 0) return table[left--];
						else return refill();
					}
					genindC(int size_L2);
					~genindC();
					uint16_t refill();
					void walk_state(StateWalkingObject *);
					std::string get_name() const;
				};
				class genindD : public vRNG16 {
					//fairly solid, RC4-style
					// 2:25, 3:27, 4:30, 5:32, 6:35, 7:37, 8:39, 9:41, 10:43
					uint16_t *table;
					uint16_t a, i;
					uint16_t mask;
					uint16_t table_size_L2;
				public:
					uint16_t raw16();
					genindD(int size_L2);
					~genindD();
					void walk_state(StateWalkingObject *);
					std::string get_name() const;
				};
				class genindE : public vRNG16 {
					//split pool
					// 1:33, 2:39, 3:46
					uint16_t *table1;
					uint16_t *table2;
					uint16_t a, i;
					uint16_t mask;
					uint16_t table_size_L2;
				public:
					uint16_t raw16();
					genindE(int size_L2);
					~genindE();
					void walk_state(StateWalkingObject *);
					std::string get_name() const;
				};
				class genindF : public vRNG16 {
					//split pool
					// 1:28, 2:34, 3:37, 4:40, 5:45
					uint16_t *table1;
					uint16_t *table2;
					uint16_t a, i;
					uint16_t mask;
					uint16_t table_size_L2;
				public:
					uint16_t raw16();
					genindF(int size_L2);
					~genindF();
					void walk_state(StateWalkingObject *);
					std::string get_name() const;
				};
			}
		}
	}
}
