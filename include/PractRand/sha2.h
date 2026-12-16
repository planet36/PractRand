#pragma once

#include "PractRand/config.h"

namespace PractRand {
	namespace Crypto {
		class SHA2_512 {
			typedef uint64_t Word;
			Word state[8];
			uint64_t length;
			union InputBlock {
				Word as_word[16];
				uint8_t as_byte[16 * sizeof(Word)];
			};
			InputBlock input_buffer;
			unsigned long leftover_input_bytes;
			void process_block();
			void process_final_block();
			Word endianness_word(Word);
			void endianness_input();
			void endianness_state();
		public:
			enum {RESULT_LENGTH = 64};
			void reset();
			void handle_input(const uint8_t *input, unsigned long length);
			void finish(uint8_t destination[RESULT_LENGTH]);
			SHA2_512() {reset();}
		};
	}//Crypto
}//PractRand
