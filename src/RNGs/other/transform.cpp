#include <string>
#include <sstream>
#include <vector>
#include <cstdint>
#include "PractRand/rng_basics.h"
#include "PractRand/rng_helpers.h"
#include <vector>
#include "PractRand/tests.h"

#include "PractRand/RNGs/other/transform.h"

namespace PractRand {
	namespace RNGs {
		namespace Polymorphic {
			namespace NotRecommended {
				void Transform64::seed(uint64_t seed_low, uint64_t seed_high) { base_rng->seed(seed_low, seed_high); }
				uint64_t Transform64::get_flags() const {return base_rng->get_flags() | FLAG::USES_INDIRECTION;}
				void Transform64::walk_state(StateWalkingObject* walker) {base_rng->walk_state(walker);}
				Transform64::~Transform64() {delete base_rng;}
				void Transform32::seed(uint64_t seed_low, uint64_t seed_high) { base_rng->seed(seed_low, seed_high); }
				uint64_t Transform32::get_flags() const {return base_rng->get_flags() | FLAG::USES_INDIRECTION;}
				void Transform32::walk_state(StateWalkingObject* walker) {base_rng->walk_state(walker);}
				Transform32::~Transform32() {delete base_rng;}
				void Transform16::seed(uint64_t seed_low, uint64_t seed_high) { base_rng->seed(seed_low, seed_high); }
				uint64_t Transform16::get_flags() const {return base_rng->get_flags() | FLAG::USES_INDIRECTION;}
				void Transform16::walk_state(StateWalkingObject* walker) {base_rng->walk_state(walker);}
				Transform16::~Transform16() {delete base_rng;}
				void Transform8::seed(uint64_t seed_low, uint64_t seed_high) { base_rng->seed(seed_low, seed_high); }
				uint64_t Transform8::get_flags() const {return base_rng->get_flags() | FLAG::USES_INDIRECTION;}
				void Transform8::walk_state(StateWalkingObject* walker) {base_rng->walk_state(walker);}
				Transform8::~Transform8() {delete base_rng;}

				void MultiplexTransformRNG::refill() { index = 0; }
				uint8_t MultiplexTransformRNG::raw8() {
					if (index >= Tests::TestBlock::SIZE) {
						refill();
						index = 1;
						return buffer->as8[0];
					}
					return buffer->as8[index++];
				}
				uint16_t MultiplexTransformRNG::raw16() {
					index += 3; index &= ~1;//round up to force alignment, and also increment position
					if (index > Tests::TestBlock::SIZE) {
						refill();
						index = 2;
						return buffer->as16[0];
					}
					uint16_t rv = *reinterpret_cast<uint16_t*>(&buffer->as8[index - 2]);//read 16 aligned bits
					return rv;
				}
				uint32_t MultiplexTransformRNG::raw32() {
					index += 7; index &= ~3;
					if (index > Tests::TestBlock::SIZE) {
						refill();
						index = 4;
						return buffer->as32[0];
					}
					uint32_t rv = *reinterpret_cast<uint32_t*>(&buffer->as8[index - 4]);
					return rv;
				}
				uint64_t MultiplexTransformRNG::raw64() {
					index += 15; index &= ~7;
					if (index > Tests::TestBlock::SIZE) {
						refill();
						index = 8;
						return buffer->as64[0];
					}
					uint64_t rv = *reinterpret_cast<uint64_t*>(&buffer->as8[index - 8]);
					return rv;
				}
				void MultiplexTransformRNG::seed(uint64_t seed_low, uint64_t seed_high) {
					index = 999999;
					for (std::vector<vRNG*>::iterator it = source_rngs.begin(); it != source_rngs.end(); it++) {
						vRNG* vrng = *it;
						vrng->seed(seed_low, seed_high);
					}
				}
				void MultiplexTransformRNG::seed(vRNG* seeder) {
					index = 999999;
					for (std::vector<vRNG*>::iterator it = source_rngs.begin(); it != source_rngs.end(); it++) {
						vRNG* vrng = *it;
						vrng->seed(seeder);
					}
					/*static bool first = true;
					if (first) {
						std::printf("\n{\n");
						for (std::vector<vRNG*>::iterator it = source_rngs.begin(); it != source_rngs.end(); it++) std::printf("\t{%s:%s}\n", (*it)->get_name().c_str(), (*it)->print_state().c_str());
						std::printf("}\n");
						first = false;
					}*/
				}
				int MultiplexTransformRNG::get_native_output_size() const {
					int lowest = 9999, highest = -1;
					for (std::vector<vRNG*>::const_iterator it = source_rngs.begin(); it != source_rngs.end(); it++) {
						int ls = (*it)->get_native_output_size();
						if (ls < lowest) lowest = ls;
						if (ls > highest) highest = ls;
					}
					if (lowest == highest) return lowest;
					return -1;
				}
				uint64_t MultiplexTransformRNG::get_flags() const {
					uint64_t anded_bits = uint64_t(-1);
					uint64_t ored_bits = uint64_t(0);
					for (std::vector<vRNG*>::const_iterator it = source_rngs.begin(); it != source_rngs.end(); it++) {
						uint64_t lf = (*it)->get_flags();
						anded_bits &= lf;
						ored_bits |= lf;
					}
					using namespace PractRand::RNGs::FLAG;
					return (OUTPUT_IS_BUFFERED | STATE_UNAVAILABLE) |
						(anded_bits & (SUPPORTS_FASTFORWARD | SUPPORTS_ENTROPY_ACCUMULATION | USES_SPECIFIED | ENDIAN_SAFE)) |
						(ored_bits & (CRYPTOGRAPHIC_SECURITY | USES_MULTIPLICATION | USES_COMPLEX_INSTRUCTIONS | USES_VARIABLE_SHIFTS | USES_INDIRECTION | USES_CYCLIC_BUFFER | USES_FLOW_CONTROL | USES_BIT_SCANS | USES_OTHER_WORD_SIZES | OUTPUT_IS_HASHED));
				}
				void MultiplexTransformRNG::walk_state(StateWalkingObject* walker) {
					for (std::vector<vRNG*>::const_iterator it = source_rngs.begin(); it != source_rngs.end(); it++) {
						(*it)->walk_state(walker);
					}
					if (!walker->is_read_only()) index = 999999;
				}
				MultiplexTransformRNG::MultiplexTransformRNG(vRNG* base_rng) {
					buffer = new Tests::TestBlock;
					index = 99999;
					source_rngs.push_back(base_rng);
				}
				MultiplexTransformRNG::MultiplexTransformRNG(const std::vector<vRNG*>& sources) {
					buffer = new Tests::TestBlock;
					index = 999999;
					source_rngs = sources;
				}
				MultiplexTransformRNG::~MultiplexTransformRNG() { delete buffer; buffer = nullptr; }


				void AddToSeed::seed(uint64_t seed_low, uint64_t seed_high) {
					seed_low += seed_modifier_low;
					seed_high += seed_modifier_high + (seed_low < seed_modifier_low ? 1 : 0);
					source_rngs[0]->seed(seed_low, seed_high);
				}
				void AddToSeed::refill() {
					MultiplexTransformRNG::refill();
					buffer->fill(source_rngs[0]);
				}
				std::string AddToSeed::get_name() const { return std::string("AddToSeed(") + source_rngs[0]->get_name() + ")"; }
				int AddToSeed::get_native_output_size() const { return source_rngs[0]->get_native_output_size(); }

				ReinterpretAsUnknown::ReinterpretAsUnknown( vRNG* rng ) : Transform8(rng) {
					PractRand::Tests::TestBlock* block = new PractRand::Tests::TestBlock;
					buffer = &block->as8[0];
					index = 8192 / OUTPUT_BITS;
				}
				ReinterpretAsUnknown::~ReinterpretAsUnknown() {
					PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer;
					delete block;
				}
				void ReinterpretAsUnknown::refill() {
					PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer;
					block->fill(base_rng);
					index = 0;
				}
				uint8_t ReinterpretAsUnknown::raw8() {
					if (index >= 8192 / OUTPUT_BITS) refill();
					return buffer[index++];
				}
				std::string ReinterpretAsUnknown::get_name() const {return std::string("AsUnknown(") + base_rng->get_name() + ")";}

				ReinterpretAs8::ReinterpretAs8( vRNG* rng ) : Transform8(rng) {
					PractRand::Tests::TestBlock* block = new PractRand::Tests::TestBlock;
					buffer = &block->as8[0];
					index = 8192 / OUTPUT_BITS;
				}
				ReinterpretAs8::~ReinterpretAs8() {
					PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer;
					delete block;
				}
				void ReinterpretAs8::refill() {
					PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer;
					block->fill(base_rng);
					index = 0;
				}
				uint8_t ReinterpretAs8::raw8() {
					if (index >= 8192 / OUTPUT_BITS) refill();
					return buffer[index++];
				}
				std::string ReinterpretAs8::get_name() const {return std::string("As8(") + base_rng->get_name() + ")";}

				ReinterpretAs16::ReinterpretAs16( vRNG* rng ) : Transform16(rng) {
					PractRand::Tests::TestBlock* block = new PractRand::Tests::TestBlock;
					buffer = &block->as16[0];
					index = 8192 / OUTPUT_BITS;
				}
				ReinterpretAs16::~ReinterpretAs16() {
					PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer;
					delete block;
				}
				void ReinterpretAs16::refill() {
					PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer;
					block->fill(base_rng);
					index = 0;
				}
				uint16_t ReinterpretAs16::raw16() {
					if (index >= 8192 / OUTPUT_BITS) refill();
					return buffer[index++];
				}
				std::string ReinterpretAs16::get_name() const {return std::string("As16(") + base_rng->get_name() + ")";}

				ReinterpretAs32::ReinterpretAs32( vRNG* rng ) : Transform32(rng) {
					PractRand::Tests::TestBlock* block = new PractRand::Tests::TestBlock;
					buffer = &block->as32[0];
					index = 8192 / OUTPUT_BITS;
				}
				ReinterpretAs32::~ReinterpretAs32() {
					PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer;
					delete block;
				}
				void ReinterpretAs32::refill() {
					PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer;
					block->fill(base_rng);
					index = 0;
				}
				uint32_t ReinterpretAs32::raw32() {
					if (index >= 8192 / OUTPUT_BITS) refill();
					return buffer[index++];
				}
				std::string ReinterpretAs32::get_name() const {return std::string("As32(") + base_rng->get_name() + ")";}

				ReinterpretAs64::ReinterpretAs64( vRNG* rng ) : Transform64(rng) {
					PractRand::Tests::TestBlock* block = new PractRand::Tests::TestBlock;
					buffer = &block->as64[0];
					index = 8192 / OUTPUT_BITS;
				}
				ReinterpretAs64::~ReinterpretAs64() {
					PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer;
					delete block;
				}
				void ReinterpretAs64::refill() {
					PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer;
					block->fill(base_rng);
					index = 0;
				}
				uint64_t ReinterpretAs64::raw64() {
					if (index >= 8192 / OUTPUT_BITS) refill();
					return buffer[index++];
				}
				std::string ReinterpretAs64::get_name() const {return std::string("As64(") + base_rng->get_name() + ")";}





				void AddInfinitive::refill() {
					MultiplexTransformRNG::refill();

					buffer->fill(source_rngs[0]);
					for (int i = 0; i < PractRand::Tests::TestBlock::SIZE / 8 && carry; i++) {
						buffer->as64[i] += carry;
						carry = buffer->as64[i] < carry ? 1 : 0;
					}
					// theoretically, carry can still be 1 after that... but it can't be higher than 1, and even 1 is functionally impossible unless the first PRNG is horribly broken

					uint8_t final_carry = carry;
					for (int sri = 1; sri < source_rngs.size(); sri++) {
						uint8_t old_carry = 0;
						for (int i = 0; i < PractRand::Tests::TestBlock::SIZE / 8; i++) {
							uint64_t tmp = source_rngs[sri]->raw64() + old_carry;
							uint8_t new_carry;
							new_carry = (!tmp && old_carry) ? 1 : 0;
							buffer->as64[i] += tmp;
							new_carry += (buffer->as64[i] < tmp) ? 1 : 0;
							old_carry = new_carry;
						}
						final_carry += old_carry;
					}
					carry = final_carry;
				}
				std::string AddInfinitive::get_name() const {
					std::string rv = "add_inf(";
					for (int sri = 0; sri < source_rngs.size(); sri++) {
						if (sri) rv += ",";
						rv += source_rngs[sri]->get_name();
					}
					rv += ")";
					return rv;
				}
				int AddInfinitive::get_native_output_size() const { return -1; }
				void Add8::refill() {
					MultiplexTransformRNG::refill();
					PractRand::Tests::TestBlock tmp;
					buffer->fill(source_rngs[0]);
					for (int sri = 1; sri < source_rngs.size(); sri++) {
						tmp.fill(source_rngs[sri]);
						for (int i = 0; i < PractRand::Tests::TestBlock::SIZE / 1; i++) buffer->as8[i] += tmp.as8[i];
					}
				}
				std::string Add8::get_name() const {
					std::string rv = "add8(";
					for (int sri = 0; sri < source_rngs.size(); sri++) {
						if (sri) rv += ",";
						rv += source_rngs[sri]->get_name();
					}
					rv += ")";
					return rv;
				}
				int Add8::get_native_output_size() const { return 8; }
				void Add16::refill() {
					MultiplexTransformRNG::refill();
					PractRand::Tests::TestBlock tmp;
					buffer->fill(source_rngs[0]);
					for (int sri = 1; sri < source_rngs.size(); sri++) {
						tmp.fill(source_rngs[sri]);
						for (int i = 0; i < PractRand::Tests::TestBlock::SIZE / 2; i++) buffer->as16[i] += tmp.as16[i];
					}
				}
				std::string Add16::get_name() const {
					std::string rv = "add16(";
					for (int sri = 0; sri < source_rngs.size(); sri++) {
						if (sri) rv += ",";
						rv += source_rngs[sri]->get_name();
					}
					rv += ")";
					return rv;
				}
				int Add16::get_native_output_size() const { return 64; }
				void Add32::refill() {
					MultiplexTransformRNG::refill();
					PractRand::Tests::TestBlock tmp;
					buffer->fill(source_rngs[0]);
					for (int sri = 1; sri < source_rngs.size(); sri++) {
						tmp.fill(source_rngs[sri]);
						for (int i = 0; i < PractRand::Tests::TestBlock::SIZE / 4; i++) buffer->as32[i] += tmp.as32[i];
					}
				}
				std::string Add32::get_name() const {
					std::string rv = "add32(";
					for (int sri = 0; sri < source_rngs.size(); sri++) {
						if (sri) rv += ",";
						rv += source_rngs[sri]->get_name();
					}
					rv += ")";
					return rv;
				}
				int Add32::get_native_output_size() const { return 64; }
				void Add64::refill() {
					MultiplexTransformRNG::refill();
					PractRand::Tests::TestBlock tmp;
					buffer->fill(source_rngs[0]);
					for (int sri = 1; sri < source_rngs.size(); sri++) {
						tmp.fill(source_rngs[sri]);
						for (int i = 0; i < PractRand::Tests::TestBlock::SIZE / 8; i++) buffer->as64[i] += tmp.as64[i];
					}
				}
				std::string Add64::get_name() const {
					std::string rv = "add64(";
					for (int sri = 0; sri < source_rngs.size(); sri++) {
						if (sri) rv += ",";
						rv += source_rngs[sri]->get_name();
					}
					rv += ")";
					return rv;
				}
				int Add64::get_native_output_size() const { return 64; }

				void Xor::refill() {
					MultiplexTransformRNG::refill();
					PractRand::Tests::TestBlock tmp;
					buffer->fill(source_rngs[0]);
					for (int sri = 1; sri < source_rngs.size(); sri++) {
						tmp.fill(source_rngs[sri]);
						for (int i = 0; i < PractRand::Tests::TestBlock::SIZE / 8; i++) buffer->as64[i] ^= tmp.as64[i];
					}
				}
				std::string Xor::get_name() const {
					std::string rv = "xor(";
					for (int sri = 0; sri < source_rngs.size(); sri++) {
						if (sri) rv += ",";
						rv += source_rngs[sri]->get_name();
					}
					rv += ")";
					return rv;
				}

				Discard16to8::Discard16to8(vRNG* base_rng_) : Transform8(base_rng_) {
					//if (base_rng_->get_native_output_size() != INPUT_BITS) std::cerr << "* warning: Discard16to8 using incorrect input size?\n";
					PractRand::Tests::TestBlock* block = new PractRand::Tests::TestBlock;
					buffer = &block->as16[0];
					index = 8192 / INPUT_BITS;
				}
				void Discard16to8::refill() { PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer; block->fill(base_rng); index = 0; }
				std::string Discard16to8::get_name() const { return std::string("Discard16to8(") + base_rng->get_name() + ")"; }
				uint8_t Discard16to8::raw8() {
					if (index >= 8192 / INPUT_BITS) refill();
					return OutWord(buffer[index++]);
				}
				Discard32to8::Discard32to8(vRNG* base_rng_) : Transform8(base_rng_) {
					//if (base_rng_->get_native_output_size() != INPUT_BITS) std::cerr << "* warning: Discard16to8 using incorrect input size?\n";
					PractRand::Tests::TestBlock* block = new PractRand::Tests::TestBlock;
					buffer = &block->as32[0];
					index = 8192 / 32;
				}
				std::string Discard32to8::get_name() const { return std::string("Discard32to8(") + base_rng->get_name() + ")"; }
				void Discard32to8::refill() { PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer; block->fill(base_rng); index = 0; }
				uint8_t Discard32to8::raw8() {
					if (index >= 8192 / INPUT_BITS) refill();
					return OutWord(buffer[index++]);
				}
				Discard64to8::Discard64to8(vRNG* base_rng_) : Transform8(base_rng_) {
					//if (base_rng_->get_native_output_size() != INPUT_BITS) std::cerr << "* warning: Discard16to8 using incorrect input size?\n";
					PractRand::Tests::TestBlock* block = new PractRand::Tests::TestBlock;
					buffer = &block->as64[0];
					index = 8192 / INPUT_BITS;
				}
				std::string Discard64to8::get_name() const { return std::string("Discard64to8(") + base_rng->get_name() + ")"; }
				void Discard64to8::refill() {
					PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer; block->fill(base_rng); index = 0;
				}
				uint8_t Discard64to8::raw8() {
					if (index >= 8192 / INPUT_BITS) refill();
					return OutWord(buffer[index++]);
				}
				Discard32to16::Discard32to16(vRNG* base_rng_) : Transform16(base_rng_) {
					//if (base_rng_->get_native_output_size() != INPUT_BITS) std::cerr << "* warning: Discard16to8 using incorrect input size?\n";
					PractRand::Tests::TestBlock* block = new PractRand::Tests::TestBlock;
					buffer = &block->as32[0];
					index = 8192 / INPUT_BITS;
				}
				std::string Discard32to16::get_name() const { return std::string("Discard32to16(") + base_rng->get_name() + ")"; }
				void Discard32to16::refill() { PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer; block->fill(base_rng); index = 0; }
				uint16_t Discard32to16::raw16() {
					if (index >= 8192 / INPUT_BITS) refill();
					return OutWord(buffer[index++]);
				}
				Discard64to16::Discard64to16(vRNG* base_rng_) : Transform16(base_rng_) {
					//if (base_rng_->get_native_output_size() != INPUT_BITS) std::cerr << "* warning: Discard16to8 using incorrect input size?\n";
					PractRand::Tests::TestBlock* block = new PractRand::Tests::TestBlock;
					buffer = &block->as64[0];
					index = 8192 / INPUT_BITS;
				}
				std::string Discard64to16::get_name() const { return std::string("Discard64to16(") + base_rng->get_name() + ")"; }
				void Discard64to16::refill() { PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer; block->fill(base_rng); index = 0; }
				uint16_t Discard64to16::raw16() {
					if (index >= 8192 / INPUT_BITS) refill();
					return OutWord(buffer[index++]);
				}
				Discard64to32::Discard64to32(vRNG* base_rng_) : Transform32(base_rng_) {
					//if (base_rng_->get_native_output_size() != INPUT_BITS) std::cerr << "* warning: Discard16to8 using incorrect input size?\n";
					PractRand::Tests::TestBlock* block = new PractRand::Tests::TestBlock;
					buffer = &block->as64[0];
					index = 8192 / INPUT_BITS;
				}
				std::string Discard64to32::get_name() const { return std::string("Discard64to32(") + base_rng->get_name() + ")"; }
				void Discard64to32::refill() { PractRand::Tests::TestBlock* block = (PractRand::Tests::TestBlock*) buffer; block->fill(base_rng); index = 0; }
				uint32_t Discard64to32::raw32() {
					if (index >= 8192 / INPUT_BITS) refill();
					return OutWord(buffer[index++]);
				}

				void GeneralizedTableTransform::seed(uint64_t seed_low, uint64_t seed_high) { base_rng->seed(seed_low, seed_high); }
				uint64_t GeneralizedTableTransform::get_flags() const {
					return base_rng->get_flags() | FLAG::USES_FLOW_CONTROL | FLAG::STATE_UNAVAILABLE;//not exactly, but close enough
				}
				GeneralizedTableTransform::~GeneralizedTableTransform() {delete base_rng;}
				void GeneralizedTableTransform::walk_state(StateWalkingObject* walker) {
					base_rng->walk_state(walker);
					buf_data = 0;
					buf_count = 0;
					finished_bytes.clear();
				}
				uint8_t GeneralizedTableTransform::raw8() {
					while (true) {
						if (!finished_bytes.empty()) {
							uint8_t rv = finished_bytes.front();
							finished_bytes.pop_front();
							return rv;
						}
						uint64_t in = base_rng->raw64();
						for (int i = 0; i < 8; i++) {
							const Entry& e = table[in & 255];
							in >>= 8;
							buf_data |= uint32_t(e.data) << buf_count;
							buf_count += e.count;
							if (buf_count >= 8) {
								finished_bytes.push_back(buf_data & 255);
								buf_count -= 8;
								buf_data >>= 8;
							}
						}
					}
				}
				static const GeneralizedTableTransform::Entry self_shrinking_table11[256] = {
					{ .data=0, .count=0 },{ .data=0, .count=0 },{ .data=0, .count=1 },{ .data=1, .count=1 },{ .data=0, .count=0 },{ .data=0, .count=0 },{ .data=0, .count=1 },{ .data=1, .count=1 },
					{ .data=0, .count=1 },{ .data=0, .count=1 },{ .data=0, .count=2 },{ .data=1, .count=2 },{ .data=1, .count=1 },{ .data=1, .count=1 },{ .data=2, .count=2 },{ .data=3, .count=2 },
					{ .data=0, .count=0 },{ .data=0, .count=0 },{ .data=0, .count=1 },{ .data=1, .count=1 },{ .data=0, .count=0 },{ .data=0, .count=0 },{ .data=0, .count=1 },{ .data=1, .count=1 },
					{ .data=0, .count=1 },{ .data=0, .count=1 },{ .data=0, .count=2 },{ .data=1, .count=2 },{ .data=1, .count=1 },{ .data=1, .count=1 },{ .data=2, .count=2 },{ .data=3, .count=2 },
					{ .data=0, .count=1 },{ .data=0, .count=1 },{ .data=0, .count=2 },{ .data=1, .count=2 },{ .data=0, .count=1 },{ .data=0, .count=1 },{ .data=0, .count=2 },{ .data=1, .count=2 },
					{ .data=0, .count=2 },{ .data=0, .count=2 },{ .data=0, .count=3 },{ .data=1, .count=3 },{ .data=1, .count=2 },{ .data=1, .count=2 },{ .data=2, .count=3 },{ .data=3, .count=3 },
					{ .data=1, .count=1 },{ .data=1, .count=1 },{ .data=2, .count=2 },{ .data=3, .count=2 },{ .data=1, .count=1 },{ .data=1, .count=1 },{ .data=2, .count=2 },{ .data=3, .count=2 },
					{ .data=2, .count=2 },{ .data=2, .count=2 },{ .data=4, .count=3 },{ .data=5, .count=3 },{ .data=3, .count=2 },{ .data=3, .count=2 },{ .data=6, .count=3 },{ .data=7, .count=3 },
					{ .data=0, .count=0 },{ .data=0, .count=0 },{ .data=0, .count=1 },{ .data=1, .count=1 },{ .data=0, .count=0 },{ .data=0, .count=0 },{ .data=0, .count=1 },{ .data=1, .count=1 },
					{ .data=0, .count=1 },{ .data=0, .count=1 },{ .data=0, .count=2 },{ .data=1, .count=2 },{ .data=1, .count=1 },{ .data=1, .count=1 },{ .data=2, .count=2 },{ .data=3, .count=2 },
					{ .data=0, .count=0 },{ .data=0, .count=0 },{ .data=0, .count=1 },{ .data=1, .count=1 },{ .data=0, .count=0 },{ .data=0, .count=0 },{ .data=0, .count=1 },{ .data=1, .count=1 },
					{ .data=0, .count=1 },{ .data=0, .count=1 },{ .data=0, .count=2 },{ .data=1, .count=2 },{ .data=1, .count=1 },{ .data=1, .count=1 },{ .data=2, .count=2 },{ .data=3, .count=2 },
					{ .data=0, .count=1 },{ .data=0, .count=1 },{ .data=0, .count=2 },{ .data=1, .count=2 },{ .data=0, .count=1 },{ .data=0, .count=1 },{ .data=0, .count=2 },{ .data=1, .count=2 },
					{ .data=0, .count=2 },{ .data=0, .count=2 },{ .data=0, .count=3 },{ .data=1, .count=3 },{ .data=1, .count=2 },{ .data=1, .count=2 },{ .data=2, .count=3 },{ .data=3, .count=3 },
					{ .data=1, .count=1 },{ .data=1, .count=1 },{ .data=2, .count=2 },{ .data=3, .count=2 },{ .data=1, .count=1 },{ .data=1, .count=1 },{ .data=2, .count=2 },{ .data=3, .count=2 },
					{ .data=2, .count=2 },{ .data=2, .count=2 },{ .data=4, .count=3 },{ .data=5, .count=3 },{ .data=3, .count=2 },{ .data=3, .count=2 },{ .data=6, .count=3 },{ .data=7, .count=3 },
					{ .data=0, .count=1 },{ .data=0, .count=1 },{ .data=0, .count=2 },{ .data=1, .count=2 },{ .data=0, .count=1 },{ .data=0, .count=1 },{ .data=0, .count=2 },{ .data=1, .count=2 },
					{ .data=0, .count=2 },{ .data=0, .count=2 },{ .data=0, .count=3 },{ .data=1, .count=3 },{ .data=1, .count=2 },{ .data=1, .count=2 },{ .data=2, .count=3 },{ .data=3, .count=3 },
					{ .data=0, .count=1 },{ .data=0, .count=1 },{ .data=0, .count=2 },{ .data=1, .count=2 },{ .data=0, .count=1 },{ .data=0, .count=1 },{ .data=0, .count=2 },{ .data=1, .count=2 },
					{ .data=0, .count=2 },{ .data=0, .count=2 },{ .data=0, .count=3 },{ .data=1, .count=3 },{ .data=1, .count=2 },{ .data=1, .count=2 },{ .data=2, .count=3 },{ .data=3, .count=3 },
					{ .data=0, .count=2 },{ .data=0, .count=2 },{ .data=0, .count=3 },{ .data=1, .count=3 },{ .data=0, .count=2 },{ .data=0, .count=2 },{ .data=0, .count=3 },{ .data=1, .count=3 },
					{ .data=0, .count=3 },{ .data=0, .count=3 },{ .data=0, .count=4 },{ .data=1, .count=4 },{ .data=1, .count=3 },{ .data=1, .count=3 },{ .data=2, .count=4 },{ .data=3, .count=4 },
					{ .data=1, .count=2 },{ .data=1, .count=2 },{ .data=2, .count=3 },{ .data=3, .count=3 },{ .data=1, .count=2 },{ .data=1, .count=2 },{ .data=2, .count=3 },{ .data=3, .count=3 },
					{ .data=2, .count=3 },{ .data=2, .count=3 },{ .data=4, .count=4 },{ .data=5, .count=4 },{ .data=3, .count=3 },{ .data=3, .count=3 },{ .data=6, .count=4 },{ .data=7, .count=4 },
					{ .data=1, .count=1 },{ .data=1, .count=1 },{ .data=2, .count=2 },{ .data=3, .count=2 },{ .data=1, .count=1 },{ .data=1, .count=1 },{ .data=2, .count=2 },{ .data=3, .count=2 },
					{ .data=2, .count=2 },{ .data=2, .count=2 },{ .data=4, .count=3 },{ .data=5, .count=3 },{ .data=3, .count=2 },{ .data=3, .count=2 },{ .data=6, .count=3 },{ .data=7, .count=3 },
					{ .data=1, .count=1 },{ .data=1, .count=1 },{ .data=2, .count=2 },{ .data=3, .count=2 },{ .data=1, .count=1 },{ .data=1, .count=1 },{ .data=2, .count=2 },{ .data=3, .count=2 },
					{ .data=2, .count=2 },{ .data=2, .count=2 },{ .data=4, .count=3 },{ .data=5, .count=3 },{ .data=3, .count=2 },{ .data=3, .count=2 },{ .data=6, .count=3 },{ .data=7, .count=3 },
					{ .data=2, .count=2 },{ .data=2, .count=2 },{ .data=4, .count=3 },{ .data=5, .count=3 },{ .data=2, .count=2 },{ .data=2, .count=2 },{ .data=4, .count=3 },{ .data=5, .count=3 },
					{ .data=4, .count=3 },{ .data=4, .count=3 },{ .data=8, .count=4 },{ .data=9, .count=4 },{ .data=5, .count=3 },{ .data=5, .count=3 },{.data=10, .count=4 },{.data=11, .count=4 },
					{ .data=3, .count=2 },{ .data=3, .count=2 },{ .data=6, .count=3 },{ .data=7, .count=3 },{ .data=3, .count=2 },{ .data=3, .count=2 },{ .data=6, .count=3 },{ .data=7, .count=3 },
					{ .data=6, .count=3 },{ .data=6, .count=3 },{.data=12, .count=4 },{.data=13, .count=4 },{ .data=7, .count=3 },{ .data=7, .count=3 },{.data=14, .count=4 },{.data=15, .count=4 }
				};
				std::string GeneralizedTableTransform::get_name() const {return name;}
				vRNG* apply_SelfShrinkTransform(vRNG* base_rng) {
					return new GeneralizedTableTransform (base_rng, self_shrinking_table11, std::string("[SShrink]") + base_rng->get_name() );
				}
				//vRNG *apply_SimpleShrinkTransform(vRNG *base_rng) {
				//	return new GeneralizedTableTransform (base_rng, NULL, std::string("[Shrink3of4]") + base_rng->get_name() );
				//}



				uint64_t BaysDurhamShuffle64::raw64() {
					uint64_t& storage = table[prev];
					uint64_t rv = storage;
					storage = base_rng->raw64();
					prev = uint8_t(storage >> index_shift) & index_mask;
					return rv;
				}
				void BaysDurhamShuffle64::seed(uint64_t seed_low, uint64_t seed_high) {
					base_rng->seed(seed_low, seed_high);
					for (int i = 0; i <= index_mask; i++)
						table[i] = base_rng->raw64();
					for (int i = 0; i <= index_mask; i++) {raw64();raw64();}
				}
				void BaysDurhamShuffle64::walk_state(StateWalkingObject* walker) {
					base_rng->walk_state(walker);
					if (!(walker->get_properties() & walker->FLAG_CLUMSY)) {
						walker->handle(index_mask);
						walker->handle(index_shift);
					}
					for (int i = 0; i <= index_mask; i++) walker->handle(table[i]);
					walker->handle(prev);
					prev &= index_mask;
				}
				std::string BaysDurhamShuffle64::get_name() const {
					std::ostringstream tmp;
					tmp << "[BDS" << (1+int(index_mask)) << "]" << base_rng->get_name();
					return tmp.str();
				}

				uint32_t BaysDurhamShuffle32::raw32() {
					uint32_t& storage = table[prev];
					uint32_t rv = storage;
					storage = base_rng->raw32();
					prev = uint8_t(storage >> index_shift) & index_mask;
					return rv;
				}
				void BaysDurhamShuffle32::seed(uint64_t seed_low, uint64_t seed_high) {
					base_rng->seed(seed_low, seed_high);
					for (int i = 0; i <= index_mask; i++)
						table[i] = base_rng->raw32();
					for (int i = 0; i <= index_mask; i++)  {raw32();raw32();}
				}
				void BaysDurhamShuffle32::walk_state(StateWalkingObject* walker) {
					base_rng->walk_state(walker);
					if (!(walker->get_properties() & walker->FLAG_CLUMSY)) {
						walker->handle(index_mask);
						walker->handle(index_shift);
					}
					for (int i = 0; i <= index_mask; i++) walker->handle(table[i]);
					walker->handle(prev);
					prev &= index_mask;
				}
				std::string BaysDurhamShuffle32::get_name() const {
					std::ostringstream tmp;
					tmp << "[BDS" << (1+int(index_mask)) << "]" << base_rng->get_name();
					return tmp.str();
				}

				uint16_t BaysDurhamShuffle16::raw16() {
					uint16_t& storage = table[prev];
					uint16_t rv = storage;
					storage = base_rng->raw32();
					prev = uint8_t(storage >> index_shift) & index_mask;
					return rv;
				}
				void BaysDurhamShuffle16::seed(uint64_t seed_low, uint64_t seed_high) {
					base_rng->seed(seed_low, seed_high);
					for (int i = 0; i <= index_mask; i++)
						table[i] = base_rng->raw32();
					for (int i = 0; i <= index_mask; i++)  {raw16();raw16();}
				}
				void BaysDurhamShuffle16::walk_state(StateWalkingObject* walker) {
					base_rng->walk_state(walker);
					if (!(walker->get_properties() & walker->FLAG_CLUMSY)) {
						walker->handle(index_mask);
						walker->handle(index_shift);
					}
					for (int i = 0; i <= index_mask; i++) walker->handle(table[i]);
					walker->handle(prev);
					prev &= index_mask;
				}
				std::string BaysDurhamShuffle16::get_name() const {
					std::ostringstream tmp;
					tmp << "[BDS" << (1+int(index_mask)) << "]" << base_rng->get_name();
					return tmp.str();
				}

				uint8_t BaysDurhamShuffle8::raw8() {
					uint8_t& storage = table[prev];
					uint8_t rv = storage;
					storage = base_rng->raw32();
					prev = uint8_t(storage >> index_shift) & index_mask;
					return rv;
				}
				void BaysDurhamShuffle8::seed(uint64_t seed_low, uint64_t seed_high) {
					base_rng->seed(seed_low, seed_high);
					for (int i = 0; i <= index_mask; i++)
						table[i] = base_rng->raw32();
					for (int i = 0; i <= index_mask; i++)  {raw8();raw8();}
				}
				void BaysDurhamShuffle8::walk_state(StateWalkingObject* walker) {
					base_rng->walk_state(walker);
					if (!(walker->get_properties() & walker->FLAG_CLUMSY)) {
						walker->handle(index_mask);
						walker->handle(index_shift);
					}
					for (int i = 0; i <= index_mask; i++) walker->handle(table[i]);
					walker->handle(prev);
					prev &= index_mask;
				}
				std::string BaysDurhamShuffle8::get_name() const {
					std::ostringstream tmp;
					tmp << "[BDS" << (1+int(index_mask)) << "]" << base_rng->get_name();
					return tmp.str();
				}
				vRNG* apply_BaysDurhamShuffle(vRNG* base_rng, int table_size_L2, int shift) {
					vRNG8* tmp8 = dynamic_cast<vRNG8*>(base_rng);
					if (tmp8)  return new BaysDurhamShuffle8 (tmp8, table_size_L2, shift >= 0 ? shift : 8-table_size_L2);
					vRNG16* tmp16 = dynamic_cast<vRNG16*>(base_rng);
					if (tmp16) return new BaysDurhamShuffle16(tmp16, table_size_L2, shift >= 0 ? shift : 16-table_size_L2);
					vRNG32* tmp32 = dynamic_cast<vRNG32*>(base_rng);
					if (tmp32) return new BaysDurhamShuffle32(tmp32, table_size_L2, shift >= 0 ? shift : 32-table_size_L2);
					vRNG64* tmp64 = dynamic_cast<vRNG64*>(base_rng);
					if (tmp64) return new BaysDurhamShuffle64(tmp64, table_size_L2, shift >= 0 ? shift : 64-table_size_L2);
					issue_error();
					return NULL;//just to quiet the warnings
				}
			}
		}
	}
}
