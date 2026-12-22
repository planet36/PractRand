#pragma once

#include "PractRand/RNGs/all.h"
#include "PractRand/RNGs/other/cbuf.h"
#include "PractRand/RNGs/other/indirection.h"
#include "PractRand/RNGs/other/lcgish.h"
#include "PractRand/RNGs/other/mt19937.h"
#include "PractRand/RNGs/other/oddball.h"
#include "PractRand/RNGs/other/simple.h"
#include "PractRand/RNGs/other/transform.h"
#include "PractRand/rng_basics.h"
#include "parse_number.h"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iterator>
#include <map>
#include <print>
#include <string>
#include <vector>

namespace Special_RNGs {
	//reads from the named file, or from standard input if no name is given
	template<typename Word>
	class _file_reader {
		void read_failed() const {
			if (file == stdin) std::println(stderr, "error reading standard input");
			else std::println(stderr, "error reading from file");
			std::exit(1);
		}
		static constexpr int BUFF_SIZE = 32768 / sizeof(Word);
		std::FILE* file;
		Word *pos, *end;
		bool ended{false};
		Word buffer[BUFF_SIZE];
		void refill() {
			const auto n = static_cast<long>(std::fread(&buffer[0], sizeof(Word), BUFF_SIZE, file));
			if (n < BUFF_SIZE) ended = true;
			if (!n) read_failed();
			pos = &buffer[0];
			end = &buffer[n];
		}
	public:
		explicit _file_reader(const char* fname = nullptr) : file(fname ? std::fopen(fname, "rb") : stdin) {
			if (!file) {
				std::println(stderr, "unable to open file \"{}\"", fname);
				std::exit(1);
			}
			refill();
		}
		~_file_reader() { if (file != stdin) (void)std::fclose(file); }
		_file_reader(const _file_reader&) = delete;
		_file_reader& operator=(const _file_reader&) = delete;
		_file_reader(_file_reader&&) = delete;
		_file_reader& operator=(_file_reader&&) = delete;
		Word read() { if (pos == end) refill(); return *(pos++); }
		// num_bytes must be a multiple of sizeof(Word)
		void read_bytes(void* dest, int64_t num_bytes) {
			auto* out = static_cast<uint8_t*>(dest);
			while (num_bytes) {
				if (pos == end) refill();
				const int64_t words = std::min<int64_t>(num_bytes / sizeof(Word), end - pos);
				const int64_t bytes = words * sizeof(Word);
				std::memcpy(out, pos, bytes);
				pos += words;
				out += bytes;
				num_bytes -= bytes;
			}
		}
	};
	class RNG_stdin : public PractRand::RNGs::vRNG8 {
		_file_reader<uint8_t> source;
		uint8_t raw8() override {
			return source.read();
		}
		void raw_bytes(void* dest, int64_t num_bytes) override { source.read_bytes(dest, num_bytes); }
		[[nodiscard]] uint64_t get_flags() const override { return PractRand::RNGs::FLAG::SEEDING_UNSUPPORTED | PractRand::RNGs::FLAG::STATE_UNAVAILABLE; }
		[[nodiscard]] std::string get_name() const override { return "RNG_stdin"; }
		[[nodiscard]] int get_native_output_size() const override {return -1;}
		void walk_state(PractRand::StateWalkingObject*) override {}
	};
	class RNG_stdin8 : public PractRand::RNGs::vRNG8 {
		_file_reader<uint8_t> source;
		uint8_t raw8() override { return source.read(); }
		void raw_bytes(void* dest, int64_t num_bytes) override { source.read_bytes(dest, num_bytes); }
		[[nodiscard]] uint64_t get_flags() const override { return PractRand::RNGs::FLAG::SEEDING_UNSUPPORTED | PractRand::RNGs::FLAG::STATE_UNAVAILABLE; }
		[[nodiscard]] std::string get_name() const override { return "RNG_stdin8"; }
		void walk_state(PractRand::StateWalkingObject*) override {}
	};
	class RNG_stdin16 : public PractRand::RNGs::vRNG16 {
		_file_reader<uint16_t> source;
		uint16_t raw16() override { return source.read(); }
		void raw_bytes(void* dest, int64_t num_bytes) override { source.read_bytes(dest, num_bytes); }
		[[nodiscard]] uint64_t get_flags() const override { return PractRand::RNGs::FLAG::SEEDING_UNSUPPORTED | PractRand::RNGs::FLAG::STATE_UNAVAILABLE; }
		[[nodiscard]] std::string get_name() const override { return "RNG_stdin16"; }
		void walk_state(PractRand::StateWalkingObject*) override {}
	};
	class RNG_stdin32 : public PractRand::RNGs::vRNG32 {
		_file_reader<uint32_t> source;
		uint32_t raw32() override { return source.read(); }
		void raw_bytes(void* dest, int64_t num_bytes) override { source.read_bytes(dest, num_bytes); }
		[[nodiscard]] uint64_t get_flags() const override { return PractRand::RNGs::FLAG::SEEDING_UNSUPPORTED | PractRand::RNGs::FLAG::STATE_UNAVAILABLE; }
		[[nodiscard]] std::string get_name() const override { return "RNG_stdin32"; }
		void walk_state(PractRand::StateWalkingObject*) override {}
	};
	class RNG_stdin64 : public PractRand::RNGs::vRNG64 {
		_file_reader<uint64_t> source;
		uint64_t raw64() override { return source.read(); }
		void raw_bytes(void* dest, int64_t num_bytes) override { source.read_bytes(dest, num_bytes); }
		[[nodiscard]] uint64_t get_flags() const override { return PractRand::RNGs::FLAG::SEEDING_UNSUPPORTED | PractRand::RNGs::FLAG::STATE_UNAVAILABLE; }
		[[nodiscard]] std::string get_name() const override { return "RNG_stdin64"; }
		void walk_state(PractRand::StateWalkingObject*) override {}
	};

	class RNG_file : public PractRand::RNGs::vRNG8 {
		_file_reader<uint8_t> source;
		std::string fname;
	public:
		uint8_t raw8() override {
			return source.read();
		}
		void raw_bytes(void* dest, int64_t num_bytes) override { source.read_bytes(dest, num_bytes); }
		[[nodiscard]] uint64_t get_flags() const override { return PractRand::RNGs::FLAG::SEEDING_UNSUPPORTED | PractRand::RNGs::FLAG::STATE_UNAVAILABLE; }
		[[nodiscard]] std::string get_name() const override { return std::string("RNG_file(\"") + fname + std::string("\")"); }
		[[nodiscard]] int get_native_output_size() const override { return -1; }
		void walk_state(PractRand::StateWalkingObject*) override {}
		explicit RNG_file(const char* name) : source(name), fname(name) {}
	};
	class RNG_file8 : public PractRand::RNGs::vRNG8 {
		_file_reader<uint8_t> source;
		std::string fname;
	public:
		uint8_t raw8() override { return source.read(); }
		void raw_bytes(void* dest, int64_t num_bytes) override { source.read_bytes(dest, num_bytes); }
		[[nodiscard]] uint64_t get_flags() const override { return PractRand::RNGs::FLAG::SEEDING_UNSUPPORTED | PractRand::RNGs::FLAG::STATE_UNAVAILABLE; }
		[[nodiscard]] std::string get_name() const override { return std::string("RNG_file8(\"") + fname + std::string("\")"); }
		void walk_state(PractRand::StateWalkingObject*) override {}
		explicit RNG_file8(const char* name) : source(name), fname(name) {}
	};
	class RNG_file16 : public PractRand::RNGs::vRNG16 {
		_file_reader<uint16_t> source;
		std::string fname;
	public:
		uint16_t raw16() override { return source.read(); }
		void raw_bytes(void* dest, int64_t num_bytes) override { source.read_bytes(dest, num_bytes); }
		[[nodiscard]] uint64_t get_flags() const override { return PractRand::RNGs::FLAG::SEEDING_UNSUPPORTED | PractRand::RNGs::FLAG::STATE_UNAVAILABLE; }
		[[nodiscard]] std::string get_name() const override { return std::string("RNG_file16(\"") + fname + std::string("\")"); }
		void walk_state(PractRand::StateWalkingObject*) override {}
		explicit RNG_file16(const char* name) : source(name), fname(name) {}
	};
	class RNG_file32 : public PractRand::RNGs::vRNG32 {
		_file_reader<uint32_t> source;
		std::string fname;
	public:
		uint32_t raw32() override { return source.read(); }
		void raw_bytes(void* dest, int64_t num_bytes) override { source.read_bytes(dest, num_bytes); }
		[[nodiscard]] uint64_t get_flags() const override { return PractRand::RNGs::FLAG::SEEDING_UNSUPPORTED | PractRand::RNGs::FLAG::STATE_UNAVAILABLE; }
		[[nodiscard]] std::string get_name() const override { return std::string("RNG_file32(\"") + fname + std::string("\")"); }
		void walk_state(PractRand::StateWalkingObject*) override {}
		explicit RNG_file32(const char* name) : source(name), fname(name) {}
	};
	class RNG_file64 : public PractRand::RNGs::vRNG64 {
		_file_reader<uint64_t> source;
		std::string fname;
	public:
		uint64_t raw64() override { return source.read(); }
		void raw_bytes(void* dest, int64_t num_bytes) override { source.read_bytes(dest, num_bytes); }
		[[nodiscard]] uint64_t get_flags() const override { return PractRand::RNGs::FLAG::SEEDING_UNSUPPORTED | PractRand::RNGs::FLAG::STATE_UNAVAILABLE; }
		[[nodiscard]] std::string get_name() const override { return std::string("RNG_file64(\"") + fname + std::string("\")"); }
		void walk_state(PractRand::StateWalkingObject*) override {}
		explicit RNG_file64(const char* name) : source(name), fname(name) {}
	};
}

namespace PractRand::RNG_Sets {
			const char* recommended_rngs[] = {
				"hc256", "trivium",
				"efiix64x48", "efiix32x48", "efiix16x48", "efiix8x48",
				"isaac64x256", "isaac32x256",
				"chacha(8)", "salsa(8)",
				"arbee",
				//"xsm64", "xsm32",
				"jsf64", "jsf32", "sfc64", "sfc32", "sfc16",
				//"rarns16", "rarns32", "rarns64",
				"mrsf64", "mrsf32",
				"mrc64", "mrc32", "mrc16",
				nullptr,
			};
			const int num_recommended_rngs = std::size(recommended_rngs) - 1;
			const char* nonrecommended_simple[] = {
				"xorshift32", "xorshift64", "xorshift32of128", "xoroshiro128plus",
				"xorwow32of96", "xorwow32x6", "xsalta16x3", "xsaltb16x3", "xsaltc16x3", "xsaltd16x3",
				"sapparot", "sap16of48", "sap32of96",
				"flea0", "jsf16",
				"sfc_v1_16", "sfc_v1_32", "sfc_v2_16", "sfc_v2_32", "sfc_v3_16", "sfc_v3_32",
				"simpleA", "simpleB", "simpleC", "simpleD", "simpleE", "simpleF", "simpleG", "simpleH", "simpleI", "simpleJ",
				"trivium_weakenedA", "trivium_weakenedB", "triviumishA", "triviumishB", "triviumishC", "triviumishD",
				"mo_Lesr32", "mo_ResrRers32", "mo_Rers32of64", "mo_Resdra32of64",
				"murmlacish",
				"gjishA", "gjishB", "gjishC", "gjishD",
				"ara16", "ara32", "ara64", "arx16", "arx32", "hara16", "harx16", "learx16", "hlearx16", "alearx16", "arac16", "arac32", "arxc16",
				"dmixc16", "dmixc32", "tridriven16", "tridriven32", "tridriven64", "didriven64",
				nullptr,
			};
			const int num_nonrecommended_simple = std::size(nonrecommended_simple) - 1;
			const char* nonrecommended_oddball[] = {
				"garthy16", "garthy32", "binarymult16", "binarymult32", "rxmult16", "multish3x32", "multish4x16",
				"mwrca16", "mwrca32", "mwrca64", "mwrcc16", "mwrcc32", "mwrcca16", "mwrcca32",
				"old_mwlac16", "mwlac_varA", "mwlac_varB", "mwlac_varC", "mwlac_varD", "mwlac_varE", "mwlac_varF",
				"mo_Cmfr32", "mo_Cmr32of64", "mulcr16", "mulcr32", "mmr16", "mmr32",
				"mulcrax8", "mulcrax16", "mulcrax32", "mulcrx16", "mulcrx32", "mulcrx64",
				"varrotA", "varrotB", "varrotC", "varrotD", "varrotE", "varrotF",
				"lxwm16", "lxwm32", "mrsf16",
				nullptr,
			};
			const int num_nonrecommended_oddball = std::size(nonrecommended_oddball) - 1;
			const char* nonrecommended_lcgish[] = {
				"lcg(16,32)", "lcg(16,40)", "lcg(16,48)", "lcg(16,56)", "lcg(16,64)", "lcg(16,72)", "lcg(16,80)", "lcg(16,88)", "lcg(16,96)", "lcg(16,104)", "lcg(16,112)", "lcg(16,120)", "lcg(16,128)",
				"xlcg(16,32)", "xlcg(16,48)", "xlcg(16,64)", "xlcg(16,80)",
				"clcg(16,48)", "clcg(16,56)", "clcg(16,64)", "clcg(16,72)", "clcg(16,80)", "clcg(16,88)", "clcg(16,95)", "clcg(16,96)",
				"cxlcg(16,48)", "cxlcg(16,56)", "cxlcg(16,64)", "cxlcg(16,72)", "cxlcg(16,80)",
				"np2clcg2_32", "np2clcg2_39", "np2clcg2_45", "np2clcg2_53", "np2clcg2_60", "np2clcg2_64", "np2clcg2_67",
				"bblcg(32,160,32)", "bblcg(32,192,32)", "bblcg(32,224,32)", "bblcg(32,256,32)", "bblcg(32,288,32)",
				"bblcg(16,64,16)", "bblcg(16,128,15)", "bblcg(16,128,16)", "bblcg(16,128,20)", "bblcg(16,256,16)", "bblcg(16,256,20)", "bblcg(16,256,24)",
				"pcg32_norot", "pcg32", "cmrg32of192", "xsh_lcg_bad",
				nullptr,
			};
			const int num_nonrecommended_lcgish = std::size(nonrecommended_lcgish) - 1;
			const char* nonrecommended_cbuf[] = {
				"mm32", "mm32_awc", "mm16of32", "mm16of32_awc", "mwc4691",
				"cbuf_accum", "cbuf_accum_big", "cbuf_2accum_small", "cbuf_2accum", "dual_cbuf_small", "dual_cbuf", "dual_cbuf_big", "dual_cbufa_small", "dual_cbuf_accum",
				"cbuf3tap_small", "cbuf3tap", "cbuf3tap_big", "cbufa2tap_small", "cbufa2tap", "cbufa2tap_big",
				"fibmul16of32", "fibmul32of64", "fibmulmix16", "fibmulmix32", "ranrot32small", "ranrot32", "ranrot32big", "ranrot3tap32small", "ranrot3tap32", "ranrot3tap32big",
				"ranrot32hetsmall", "ranrot32het", "ranrot32hetbig",
				"mt19937_unhashed", "mt19937", "salsa(3)", "chacha(3)", "salsa(4)", "chacha(4)",
				"chacha_weakenedA(7)", "chacha_weakenedA(8)", "chacha_weakenedA(9)", "chacha_weakenedA(10)", "chacha_weakenedB(8)", "chacha_weakenedB(9)", "chacha_weakenedB(10)", "chacha_weakenedB(11)",
				nullptr,
			};
			const int num_nonrecommended_cbuf = std::size(nonrecommended_cbuf) - 1;
			const char* nonrecommended_indirect[] = {
				"ibaa8x(1)", "ibaa8x(2)", "ibaa8x(3)", "ibaa16x(1)", "ibaa16x(2)", "ibaa16x(3)", "ibaa32x(1)", "ibaa32x(2)", "ibaa32x(3)",
				"rc4_weakenedA", "rc4_weakenedB", "rc4_weakenedC", "rc4_weakenedD", "rc4",
				"isaac16x(2)", "isaac16x(3)", "isaac16x(4)", "isaac32x(2)", "isaac32x(3)", "isaac32x(4)", "isaac32x(5)",
				"genindA(5)", "genindA(7)", "genindA(9)", "genindB(1)", "genindB(2)", "genindB(3)", "genindB(4)",
				"genindC(2)", "genindC(3)", "genindC(4)", "genindC(5)", "genindD(3)", "genindD(6)", "genindD(9)",
				"genindE(1)", "genindE(2)", "genindE(3)", "genindF(1)", "genindF(2)", "genindF(3)", "genindF(4)", "genindF(5)",
				nullptr,
			};
			const int num_nonrecommended_indirect = std::size(nonrecommended_indirect) - 1;
			const int num_nonrecommended = num_nonrecommended_simple + num_nonrecommended_lcgish + num_nonrecommended_cbuf + num_nonrecommended_indirect + num_nonrecommended_oddball;
}


namespace RNG_Factories {
	std::map<std::string, PractRand::RNGs::vRNG* (*)(std::vector<std::string>& params)> RNG_factory_index;
/*	struct RNG_Description {
		const char *name;
		const char *full_name;
		PractRand::RNGs::vRNG *(*factory)(std::vector<std::string> &);
		const char *description;
		const char *param_description;
		int quality;
		int quality_subscores;//decimal digits for each quality subscore - empirical, cycle lengths, statespace, analysis
		int speed;
		int word;
		int size;
		uint64_t flags;
	};*/

	bool parse_argument_list(const std::string& raw, std::string& name, std::vector<std::string>& parameters) {
		// "BDS(BDS(chacha(8),4),8)" -> "BDS", "BDS(chacha(8),4)", "8"
		// that is, function name, parameter 1, parameter 2, ...
		parameters.clear();
		const char* base = raw.c_str();
		const char* tmp = strpbrk(base, "(,)");
		if (!tmp) {
			name = raw;
			return true;
		}
		if (*tmp != '(') return false;
		if (tmp == base) return false;//zero length name not allowed
		std::size_t checkpoint_pos = tmp-base+1;
		name = raw.substr(0, checkpoint_pos-1);
		int level = 1;
		while (level) {
			tmp = strpbrk(tmp+1, "(,)");
			if (!tmp) { return false; }
			else if (*tmp == '(') { level++; }
			else if (*tmp == ')' || *tmp == ',') {
				if (level == 1) {
					std::size_t new_checkpoint = tmp-base+1;
					if (new_checkpoint == checkpoint_pos + 1) return false;//parameter = empty string
					parameters.push_back(raw.substr(checkpoint_pos,new_checkpoint-checkpoint_pos-1));
					checkpoint_pos = new_checkpoint;
				}
				if (*tmp == ')') level--;
			}
		}
		return checkpoint_pos == raw.size();
	}
	PractRand::RNGs::vRNG* create_rng(const std::string& raw, std::string* error_message = nullptr) {
		std::string rng_name;
		std::vector<std::string> parameters;
		if (!parse_argument_list(raw, rng_name, parameters)) return nullptr;
		auto it = RNG_factory_index.find(rng_name);
		if (it == RNG_factory_index.end()) return nullptr;
		unsigned long os = parameters.size();
		PractRand::RNGs::vRNG* rng = it->second(parameters);
		if (error_message && !rng && os < parameters.size()) *error_message = parameters[os];
		return rng;
	}

	PractRand::RNGs::vRNG* rngset_lookup_recommended(std::vector<std::string>& params) {
		if (params.empty()) { params.emplace_back("rngset lookup requires index"); return nullptr; }
		int index = 0;
		if (!parse_number(params.front(), index)) { params.emplace_back("rngset lookup index must be an integer"); return nullptr; }
		using PractRand::RNG_Sets::num_recommended_rngs;
		using PractRand::RNG_Sets::recommended_rngs;
		if (index < 1 || index > num_recommended_rngs) { params.emplace_back("rngset lookup index out of range"); return nullptr; }
		return create_rng(recommended_rngs[index - 1]);
	}
	PractRand::RNGs::vRNG* rngset_lookup_nonrecommended_simple(std::vector<std::string>& params) {
		if (params.empty()) { params.emplace_back("rngset lookup requires index"); return nullptr; }
		int index = 0;
		if (!parse_number(params.front(), index)) { params.emplace_back("rngset lookup index must be an integer"); return nullptr; }
		using PractRand::RNG_Sets::nonrecommended_simple;
		using PractRand::RNG_Sets::num_nonrecommended_simple;
		if (index < 1 || index > num_nonrecommended_simple) { params.emplace_back("rngset lookup index out of range"); return nullptr; }
		return create_rng(nonrecommended_simple[index - 1]);
	}
	PractRand::RNGs::vRNG* rngset_lookup_nonrecommended_oddball(std::vector<std::string>& params) {
		if (params.empty()) { params.emplace_back("rngset lookup requires index"); return nullptr; }
		int index = 0;
		if (!parse_number(params.front(), index)) { params.emplace_back("rngset lookup index must be an integer"); return nullptr; }
		using PractRand::RNG_Sets::nonrecommended_oddball;
		using PractRand::RNG_Sets::num_nonrecommended_oddball;
		if (index < 1 || index > num_nonrecommended_oddball) { params.emplace_back("rngset lookup index out of range"); return nullptr; }
		return create_rng(nonrecommended_oddball[index - 1]);
	}
	PractRand::RNGs::vRNG* rngset_lookup_nonrecommended_lcgish(std::vector<std::string>& params) {
		if (params.empty()) { params.emplace_back("rngset lookup requires index"); return nullptr; }
		int index = 0;
		if (!parse_number(params.front(), index)) { params.emplace_back("rngset lookup index must be an integer"); return nullptr; }
		using PractRand::RNG_Sets::nonrecommended_lcgish;
		using PractRand::RNG_Sets::num_nonrecommended_lcgish;
		if (index < 1 || index > num_nonrecommended_lcgish) { params.emplace_back("rngset lookup index out of range"); return nullptr; }
		return create_rng(nonrecommended_lcgish[index - 1]);
	}
	PractRand::RNGs::vRNG* rngset_lookup_nonrecommended_cbuf(std::vector<std::string>& params) {
		if (params.empty()) { params.emplace_back("rngset lookup requires index"); return nullptr; }
		int index = 0;
		if (!parse_number(params.front(), index)) { params.emplace_back("rngset lookup index must be an integer"); return nullptr; }
		using PractRand::RNG_Sets::nonrecommended_cbuf;
		using PractRand::RNG_Sets::num_nonrecommended_cbuf;
		if (index < 1 || index > num_nonrecommended_cbuf) { params.emplace_back("rngset lookup index out of range"); return nullptr; }
		return create_rng(nonrecommended_cbuf[index - 1]);
	}
	PractRand::RNGs::vRNG* rngset_lookup_nonrecommended_indirect(std::vector<std::string>& params) {
		if (params.empty()) { params.emplace_back("rngset lookup requires index"); return nullptr; }
		int index = 0;
		if (!parse_number(params.front(), index)) { params.emplace_back("rngset lookup index must be an integer"); return nullptr; }
		using PractRand::RNG_Sets::nonrecommended_indirect;
		using PractRand::RNG_Sets::num_nonrecommended_indirect;
		if (index < 1 || index > num_nonrecommended_indirect) { params.emplace_back("rngset lookup index out of range"); return nullptr; }
		return create_rng(nonrecommended_indirect[index - 1]);
	}
	PractRand::RNGs::vRNG* rngset_lookup_nonrecommended(std::vector<std::string>& params) {
		if (params.empty()) { params.emplace_back("rngset lookup requires index"); return nullptr; }
		int index = 0;
		if (!parse_number(params.front(), index)) { params.emplace_back("rngset lookup index must be an integer"); return nullptr; }
		using PractRand::RNG_Sets::nonrecommended_cbuf;
		using PractRand::RNG_Sets::nonrecommended_indirect;
		using PractRand::RNG_Sets::nonrecommended_lcgish;
		using PractRand::RNG_Sets::nonrecommended_oddball;
		using PractRand::RNG_Sets::nonrecommended_simple;
		using PractRand::RNG_Sets::num_nonrecommended_cbuf;
		using PractRand::RNG_Sets::num_nonrecommended_indirect;
		using PractRand::RNG_Sets::num_nonrecommended_lcgish;
		using PractRand::RNG_Sets::num_nonrecommended_oddball;
		using PractRand::RNG_Sets::num_nonrecommended_simple;
		if (index < 1) {// || index > num_nonrecommended_simple + num_nonrecommended_nonlcg + num_nonrecommended_lcgish + num_nonrecommended_cbuf + num_nonrecommended_indirect) {
			params.emplace_back("rngset lookup index out of range");
			return nullptr;
		}
		if (index <= num_nonrecommended_simple) return create_rng(nonrecommended_simple[index - 1]);
		index -= num_nonrecommended_simple;
		if (index <= num_nonrecommended_oddball) return create_rng(nonrecommended_oddball[index - 1]);
		index -= num_nonrecommended_oddball;
		if (index <= num_nonrecommended_lcgish) return create_rng(nonrecommended_lcgish[index - 1]);
		index -= num_nonrecommended_lcgish;
		if (index <= num_nonrecommended_cbuf) return create_rng(nonrecommended_cbuf[index - 1]);
		index -= num_nonrecommended_cbuf;
		if (index <= num_nonrecommended_indirect) return create_rng(nonrecommended_indirect[index - 1]);
		params.emplace_back("rngset lookup index out of range");
		return nullptr;
	}
	template<class RNG>
	PractRand::RNGs::vRNG* _generic_recommended_RNG_factory(std::vector<std::string>& params) {
		if (!params.empty()) return nullptr;
		return new RNG(PractRand::SEED_NONE);
	}
	template<class RNG>
	PractRand::RNGs::vRNG* _generic_notrecommended_RNG_factory(std::vector<std::string>& params) {
		if (!params.empty()) return nullptr;
		return new RNG();
	}
	PractRand::RNGs::vRNG* np2lcg_factory(std::vector<std::string>& params) {
		if (params.size() != 4) { params.emplace_back("wrong number of parameters to np2lcg - should be np2lcg(out_bits,modulus,multiplier,additive)"); return nullptr; }
		int out_bits = 0;
		uint32_t m = 0, a = 0, c = 0;
		if (!parse_number(params[0], out_bits) || !parse_number(params[1], m) || !parse_number(params[2], a) || !parse_number(params[3], c)) { params.emplace_back("np2lcg parameters must be integers"); return nullptr; }
		if (m == 0 || a >= m || c >= m) { params.emplace_back("np2lcg parameters out of range - modulus must be nonzero, and multiplier and additive less than modulus"); return nullptr; }
		if (out_bits == 8) {
			return new PractRand::RNGs::Polymorphic::NotRecommended::np2lcg8_varqual(m, a, c);
		}
		else if (out_bits == 16) {
			return new PractRand::RNGs::Polymorphic::NotRecommended::np2lcg16_varqual(m, a, c);
		}
		else if (out_bits == 32) {
			return new PractRand::RNGs::Polymorphic::NotRecommended::np2lcg32_varqual(m, a, c);
		}
		params.emplace_back("np2lcg out_bits must be 8 or 16 or 32 bits");
		return nullptr;
	}
	PractRand::RNGs::vRNG* lcg_factory(std::vector<std::string>& params) {
		if (params.size() != 2) {params.emplace_back("wrong number of parameters to lcg - should be lcg(out_bits,total_bits)");return nullptr;}
		int out_bits = 0;
		int total_bits = 0;
		if (!parse_number(params[0], out_bits) || !parse_number(params[1], total_bits)) {params.emplace_back("lcg parameters must be integers");return nullptr;}
		if (out_bits!=8 && out_bits != 16 && out_bits != 32) {params.emplace_back("lcg out_bits must be 8, 16, or 32 bits");return nullptr;}
		if (total_bits < out_bits || total_bits > 128) {params.emplace_back("lcg total_bits invalid: must be out_bits <= total_bits <= 128");return nullptr;}
		if (out_bits == 8) {
			if (total_bits <= 64)
				return  new PractRand::RNGs::Polymorphic::NotRecommended::lcg8of64_varqual(total_bits - out_bits);
			else return new PractRand::RNGs::Polymorphic::NotRecommended::lcg8of128_varqual(total_bits - out_bits);
		}
		else if (out_bits == 16) {
			if (total_bits <= 64)
				return  new PractRand::RNGs::Polymorphic::NotRecommended::lcg16of64_varqual( total_bits - out_bits);
			else return new PractRand::RNGs::Polymorphic::NotRecommended::lcg16of128_varqual(total_bits - out_bits);
		}
		else /*if (out_bits == 32)*/ {
			if (total_bits <= 64)
				return  new PractRand::RNGs::Polymorphic::NotRecommended::lcg32of64_varqual( total_bits - out_bits);
			else return new PractRand::RNGs::Polymorphic::NotRecommended::lcg32of128_varqual(total_bits - out_bits);
		}
	}
	PractRand::RNGs::vRNG* xlcg_factory(std::vector<std::string>& params) {
		if (params.size() != 2) {params.emplace_back("wrong number of parameters to xlcg - should be xlcg(out_bits,total_bits)");return nullptr;}
		int out_bits = 0;
		int total_bits = 0;
		if (!parse_number(params[0], out_bits) || !parse_number(params[1], total_bits)) {params.emplace_back("xlcg parameters must be integers");return nullptr;}
		if (out_bits!=8 && out_bits != 16 && out_bits != 32) {params.emplace_back("xlcg out_bits must be 8, 16, or 32 bits");return nullptr;}
		if (total_bits < out_bits || total_bits > 128) {params.emplace_back("xlcg total_bits invalid: must be out_bits <= total_bits <= 64");return nullptr;}
		if (out_bits == 8) {
			if (total_bits <= 64)
				return new PractRand::RNGs::Polymorphic::NotRecommended::xlcg8of64_varqual(total_bits - out_bits);
			else return new PractRand::RNGs::Polymorphic::NotRecommended::xlcg8of128_varqual(total_bits - out_bits);
		}
		else if (out_bits == 16) {
			if (total_bits <= 64)
				return new PractRand::RNGs::Polymorphic::NotRecommended::xlcg16of64_varqual(total_bits - out_bits);
			else return new PractRand::RNGs::Polymorphic::NotRecommended::xlcg16of128_varqual(total_bits - out_bits);
		}
		else if (out_bits == 32) {
			if (total_bits <= 64)
				return new PractRand::RNGs::Polymorphic::NotRecommended::xlcg32of64_varqual(total_bits - out_bits);
			else return new PractRand::RNGs::Polymorphic::NotRecommended::xlcg32of128_varqual(total_bits - out_bits);
		}
		else { return nullptr; }
	}
	PractRand::RNGs::vRNG* clcg_factory(std::vector<std::string>& params) {
		if (params.size() != 2) {params.emplace_back("wrong number of parameters to clcg - should be clcg(out_bits,total_bits)");return nullptr;}
		int out_bits = 0;
		int total_bits = 0;
		if (!parse_number(params[0], out_bits) || !parse_number(params[1], total_bits)) {params.emplace_back("clcg parameters must be integers");return nullptr;}
		if (out_bits!=8 && out_bits != 16 && out_bits != 32) {params.emplace_back("clcg out_bits must be 8, 16, or 32 bits");return nullptr;}
		if (total_bits < (out_bits+31) || total_bits > 108) {params.emplace_back("clcg total_bits invalid: must satisfy out_bits+31 <= total_bits <= 108");return nullptr;}
		if (total_bits <= 31 + 64) {
			if (out_bits == 8) return new PractRand::RNGs::Polymorphic::NotRecommended::clcg8of95_varqual(total_bits - out_bits - 31);
			else if (out_bits == 16) return new PractRand::RNGs::Polymorphic::NotRecommended::clcg16of95_varqual(total_bits - out_bits - 31);
			else if (out_bits == 32) return new PractRand::RNGs::Polymorphic::NotRecommended::clcg32of95_varqual(total_bits - out_bits - 31);
		}
		else {
			if (out_bits == 8) return new PractRand::RNGs::Polymorphic::NotRecommended::clcg8of108_varqual(total_bits - out_bits - PractRand::RNGs::Polymorphic::NotRecommended::clcg8of108_varqual::NP2LCG_BITS);
			else if (out_bits == 16) return new PractRand::RNGs::Polymorphic::NotRecommended::clcg16of108_varqual(total_bits - out_bits - PractRand::RNGs::Polymorphic::NotRecommended::clcg16of108_varqual::NP2LCG_BITS);
			else if (out_bits == 32) return new PractRand::RNGs::Polymorphic::NotRecommended::clcg32of108_varqual(total_bits - out_bits - PractRand::RNGs::Polymorphic::NotRecommended::clcg32of108_varqual::NP2LCG_BITS);
		}
		params.emplace_back("unreachable path");
		return nullptr;
	}
	PractRand::RNGs::vRNG* cxlcg_factory(std::vector<std::string>& params) {
		if (params.size() != 2) {params.emplace_back("wrong number of parameters to clcg - should be clcg(out_bits,total_bits)");return nullptr;}
		int out_bits = 0;
		int total_bits = 0;
		if (!parse_number(params[0], out_bits) || !parse_number(params[1], total_bits)) {params.emplace_back("cxlcg parameters must be integers");return nullptr;}
		if (out_bits!=8 && out_bits != 16 && out_bits != 32) {params.emplace_back("cxlcg out_bits must be 8, 16, or 32 bits");return nullptr;}
		if (total_bits < (out_bits+31) || total_bits > 95) {params.emplace_back("cxlcg total_bits invalid: must be out_bits+31 <= total_bits <= 95");return nullptr;}
		if (out_bits == 8) return new PractRand::RNGs::Polymorphic::NotRecommended::cxlcg8of96_varqual(total_bits - out_bits - 31);
		else if (out_bits == 16) return new PractRand::RNGs::Polymorphic::NotRecommended::cxlcg16of96_varqual(total_bits - out_bits - 31);
		else if (out_bits == 32) return new PractRand::RNGs::Polymorphic::NotRecommended::cxlcg32of96_varqual(total_bits - out_bits - 31);
		else return nullptr;
	}
	PractRand::RNGs::vRNG* bigbadlcg_factory(std::vector<std::string>& params) {
		if (params.size() != 3) { params.emplace_back("wrong number of parameters to bigbadlcg - should be bigbadlcg(out_bits,total_bits,shift)"); return nullptr; }
		int out_bits = 0;
		int total_bits = 0;
		int shift = 0;
		if (!parse_number(params[0], out_bits) || !parse_number(params[1], total_bits) || !parse_number(params[2], shift)) { params.emplace_back("bigbadlcg parameters must be integers"); return nullptr; }
		if (out_bits != 8 && out_bits != 16 && out_bits != 32 && out_bits != 64) { params.emplace_back("bigbadlcg out_bits must be 8, 16, 32, or 64 bits"); return nullptr; }
		if (total_bits < out_bits || total_bits > 1024) { params.emplace_back("bigbadlcg total_bits invalid: must be out_bits <= total_bits <= 1024"); return nullptr; }
		if (out_bits == 8) return new PractRand::RNGs::Polymorphic::NotRecommended::bigbadlcg8X(total_bits - out_bits, shift);
		else if (out_bits == 16) return new PractRand::RNGs::Polymorphic::NotRecommended::bigbadlcg16X(total_bits - out_bits, shift);
		else if (out_bits == 32) return new PractRand::RNGs::Polymorphic::NotRecommended::bigbadlcg32X(total_bits - out_bits, shift);
		else if (out_bits == 64) return new PractRand::RNGs::Polymorphic::NotRecommended::bigbadlcg64X(total_bits - out_bits, shift);
		else return nullptr;
	}
	PractRand::RNGs::vRNG* chacha_factory(std::vector<std::string>& params) {
		if (params.size() > 1) {params.emplace_back("too many parameters for chacha");return nullptr;}
		if (params.empty()) return new PractRand::RNGs::Polymorphic::chacha(PractRand::SEED_NONE);
		std::string& param = params[0];
		int value = 0;
		for (char c : param) {
			if (c < '0' || c > '9') {params.emplace_back("parameter must be an integer between 1 and 255, inclusive");return nullptr;}
			value = value * 10 + (c - '0');
			if (value > 255) {params.emplace_back("number of rounds too high for chacha");return nullptr;}
		}
		if (value < 1) {params.emplace_back("number of rounds too low for chacha");return nullptr;}
		auto* rng = new PractRand::RNGs::Polymorphic::chacha(PractRand::SEED_NONE);
		rng->set_rounds(value);
		return rng;
	}
	PractRand::RNGs::vRNG* salsa_factory(std::vector<std::string>& params) {
		if (params.size() > 1) {params.emplace_back("too many parameters for salsa");return nullptr;}
		if (params.empty()) return new PractRand::RNGs::Polymorphic::salsa(PractRand::SEED_NONE);
		std::string& param = params[0];
		int value = 0;
		for (char c : param) {
			if (c < '0' || c > '9') {params.emplace_back("parameter must be an integer between 1 and 255, inclusive");return nullptr;}
			value = value * 10 + (c - '0');
			if (value > 255) {params.emplace_back("number of rounds too high for salsa");return nullptr;}
		}
		if (value < 1) {params.emplace_back("number of rounds too low for salsa");return nullptr;}
		auto* rng = new PractRand::RNGs::Polymorphic::salsa(PractRand::SEED_NONE);
		rng->set_rounds(value);
		return rng;
	}
	PractRand::RNGs::vRNG* SelfShrink_factory(std::vector<std::string>& params) {
		//SShrink(BaseRNG)
		if (params.size() != 1) return nullptr;
		PractRand::RNGs::vRNG* rng = create_rng(params[0]);
		if (!rng) return nullptr;
		return PractRand::RNGs::Polymorphic::NotRecommended::apply_SelfShrinkTransform(rng);
	}
	PractRand::RNGs::vRNG* BDS_factory(std::vector<std::string>& params) {
		//BDS(BaseRNG,log2_of_table_size)
		if (params.size() < 2 || params.size() > 3) return nullptr;
		int L2 = 0;
		if (!parse_number(params[1], L2) || L2 < 1 || L2 > 16) return nullptr;
		int shift = -1;
		if (params.size() == 3 && !parse_number(params[2], shift)) return nullptr;
		PractRand::RNGs::vRNG* rng = create_rng(params[0]);
		if (!rng) return nullptr;
		return PractRand::RNGs::Polymorphic::NotRecommended::apply_BaysDurhamShuffle(rng, L2, shift);
	}
	PractRand::RNGs::vRNG* AddToSeed_factory(std::vector<std::string>& params) {
		//AddToSeed(BaseRNG,uint64_t)
		//AddToSeed(BaseRNG,uint64_t,uint64_t)
		if (params.size() < 2 || params.size() > 3) return nullptr;
		uint64_t sm_low = 0;
		if (!parse_number(params[1], sm_low)) return nullptr;
		uint64_t sm_high = 0;
		if (params.size() == 3 && !parse_number(params[2], sm_high)) return nullptr;
		PractRand::RNGs::vRNG* rng = create_rng(params[0]);
		if (!rng) return nullptr;
		return new PractRand::RNGs::Polymorphic::NotRecommended::AddToSeed(rng, sm_low, sm_high);
	}
	PractRand::RNGs::vRNG* GenericAdd_factory(std::vector<std::string>& params) {
		if (params.empty()) return nullptr;
		std::vector<PractRand::RNGs::vRNG*> source_rngs;
		int word_size = 0;
		for (const auto& param : params) {
			PractRand::RNGs::vRNG* rng = create_rng(param);
			if (!rng) {
				for (auto* source_rng : source_rngs) delete source_rng;
				return nullptr;
			}
			int w = rng->get_native_output_size();
			// NOLINTNEXTLINE(bugprone-branch-clone)
			if (source_rngs.empty()) word_size = w;
			else if (word_size == -1 || w == -1) word_size = -1;
			else if (w > word_size) word_size = w;
			source_rngs.push_back(rng);
		}
		if (word_size == 64) return new PractRand::RNGs::Polymorphic::NotRecommended::Add64(source_rngs);
		if (word_size == 32) return new PractRand::RNGs::Polymorphic::NotRecommended::Add32(source_rngs);
		if (word_size == 16) return new PractRand::RNGs::Polymorphic::NotRecommended::Add16(source_rngs);
		if (word_size == 8) return new PractRand::RNGs::Polymorphic::NotRecommended::Add8(source_rngs);
		return new PractRand::RNGs::Polymorphic::NotRecommended::AddInfinitive(source_rngs);
	}
	template<class RNG>
	PractRand::RNGs::vRNG* _generic_single_parameter_transform_RNG_factory(std::vector<std::string>& params) {
		if (params.size() != 1) return nullptr;
		PractRand::RNGs::vRNG* rng = create_rng(params[0]);
		if (!rng) return nullptr;
		return new RNG(rng);
	}
	template<class RNG>
	PractRand::RNGs::vRNG* _generic_variable_parameter_transform_RNG_factory(std::vector<std::string>& params) {
		if (params.empty()) return nullptr;
		std::vector<PractRand::RNGs::vRNG*> source_rngs;
		PractRand::RNGs::vRNG* rng = nullptr;
		for (const auto& param : params) {
			rng = create_rng(param);
			if (!rng) return nullptr;
			source_rngs.push_back(rng);
		}
		rng = new RNG(source_rngs);
		if (rng) return rng;
		for (unsigned int i = 0; i < params.size(); i++) delete source_rngs[i];
		return nullptr;
	}
	template<class RNG>
	PractRand::RNGs::vRNG* _generic_single_parameter_RNG_factory(std::vector<std::string>& params) {
		if (params.size() != 1) return nullptr;
		int param = 0;
		if (!parse_number(params[0], param)) return nullptr;
		return new RNG(param);
	}
	template<class RNG>
	PractRand::RNGs::vRNG* _generic_single_text_parameter_RNG_factory(std::vector<std::string>& params) {
		if (params.size() != 1) return nullptr;
		return new RNG(params[0].c_str());
	}
	template<class RNG>
	PractRand::RNGs::vRNG* _generic_two_parameter_RNG_factory(std::vector<std::string>& params) {
		if (params.size() != 2) return nullptr;
		int param0 = 0;
		int param1 = 0;
		if (!parse_number(params[0], param0) || !parse_number(params[1], param1)) return nullptr;
		return new RNG(param0,param1);
	}
	void register_recommended_RNGs() {
#define REGISTER_RNG_0(RNG) RNG_Factories::RNG_factory_index[ #RNG ] = _generic_recommended_RNG_factory<PractRand::RNGs::Polymorphic:: RNG>;
//#define REGISTER_RNG_0(RNG,DESC) register_rng( #RNG , _generic_recommended_RNG_factory<PractRand::RNGs::Polymorphic:: RNG>, DESC);
	//{ name, full_name, factory, description, param_description, quality, speed, word, size, flags };
//		RNG_Description rngs[] = {
//			{
//		};
		RNG_Factories::RNG_factory_index["recommended_rngs"] = rngset_lookup_recommended;
		//REGISTER_RNG_0(xsm32)
		//REGISTER_RNG_0( xsm64 )
		REGISTER_RNG_0( hc256 )
		REGISTER_RNG_0( isaac32x256 )
		REGISTER_RNG_0( isaac64x256 )
		REGISTER_RNG_0( efiix8min )
		REGISTER_RNG_0( efiix8x48 )
		REGISTER_RNG_0( efiix16x48 )
		REGISTER_RNG_0( efiix32x48 )
		REGISTER_RNG_0( efiix64x48 )
		REGISTER_RNG_0( jsf32 )
		REGISTER_RNG_0( jsf64 )
		REGISTER_RNG_0( sfc16 )
		REGISTER_RNG_0( sfc32 )
		REGISTER_RNG_0( sfc64 )
		REGISTER_RNG_0( mrc16 )
		REGISTER_RNG_0( mrc32 )
		REGISTER_RNG_0( mrc64 )
		REGISTER_RNG_0( mrsf32 )
		REGISTER_RNG_0( mrsf64 )
		//REGISTER_RNG_0( rarns16 )
		//REGISTER_RNG_0( rarns32 )
		//REGISTER_RNG_0( rarns64 )
		REGISTER_RNG_0( arbee )
		REGISTER_RNG_0( trivium )
		REGISTER_RNG_0( sha2_based_pool )
		RNG_Factories::RNG_factory_index[ "chacha" ] = chacha_factory;
		RNG_Factories::RNG_factory_index[ "salsa" ] = salsa_factory;
#undef REGISTER_RNG_0
	}
	void register_input_RNGs() {
#define REGISTER_RNG_0(RNG) RNG_Factories::RNG_factory_index[ #RNG ] = _generic_notrecommended_RNG_factory<  Special_RNGs:: RNG_ ## RNG>;
#define REGISTER_RNG_1(RNG) RNG_Factories::RNG_factory_index[ #RNG ] = _generic_single_text_parameter_RNG_factory< Special_RNGs:: RNG_ ## RNG>;
		RNG_Factories::RNG_factory_index["stdin"] = _generic_notrecommended_RNG_factory<Special_RNGs::RNG_stdin>;
		REGISTER_RNG_0(stdin8)
		REGISTER_RNG_0(stdin16)
		REGISTER_RNG_0(stdin32)
		REGISTER_RNG_0(stdin64)

		REGISTER_RNG_1(file)
		REGISTER_RNG_1(file8)
		REGISTER_RNG_1(file16)
		REGISTER_RNG_1(file32)
		REGISTER_RNG_1(file64)
#undef REGISTER_RNG_1
#undef REGISTER_RNG_0
	}
	void register_nonrecommended_RNGs() {
		RNG_Factories::RNG_factory_index["nonrecommended_rngs_simple"] = rngset_lookup_nonrecommended_simple;
		RNG_Factories::RNG_factory_index["nonrecommended_rngs_lcgish"] = rngset_lookup_nonrecommended_lcgish;
		RNG_Factories::RNG_factory_index["nonrecommended_rngs_cbuf"] = rngset_lookup_nonrecommended_cbuf;
		RNG_Factories::RNG_factory_index["nonrecommended_rngs_indirect"] = rngset_lookup_nonrecommended_indirect;
		RNG_Factories::RNG_factory_index["nonrecommended_rngs_oddball"] = rngset_lookup_nonrecommended_oddball;
		RNG_Factories::RNG_factory_index["nonrecommended_rngs"] = rngset_lookup_nonrecommended;
#define REGISTER_RNG_0(RNG) RNG_Factories::RNG_factory_index[ #RNG ] = _generic_notrecommended_RNG_factory<  PractRand::RNGs::Polymorphic::NotRecommended:: RNG>;
#define REGISTER_RNG_1(RNG) RNG_Factories::RNG_factory_index[ #RNG ] = _generic_single_parameter_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended:: RNG>;
#define REGISTER_RNG_2(RNG) RNG_Factories::RNG_factory_index[ #RNG ] = _generic_two_parameter_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended:: RNG>;
		// include/PractRand/RNGs/other/simple.h
		REGISTER_RNG_0(zeroes)
		REGISTER_RNG_0(weyl32)
		REGISTER_RNG_0(weyl64)
		REGISTER_RNG_0(xsalta16x3)
		REGISTER_RNG_0(xsaltb16x3)
		REGISTER_RNG_0(xsaltc16x3)
		REGISTER_RNG_0(xsaltd16x3)
		REGISTER_RNG_0(xorshift32)
		REGISTER_RNG_0(xorshift64)
		REGISTER_RNG_0(xorshift32of128)
		REGISTER_RNG_0(xorshift64of128)
		REGISTER_RNG_0(xorshift16of32)
		REGISTER_RNG_0(xorshift32of64)
		REGISTER_RNG_0(xorshift32x4)
		REGISTER_RNG_0(xorwow32plus32)
		REGISTER_RNG_0(xorwow32of96)
		REGISTER_RNG_0(xorwow32x6)
		REGISTER_RNG_0(xorshift128plus)
		REGISTER_RNG_0(xoroshiro128plus)
		REGISTER_RNG_0(xoroshiro128plus_2p64)
		REGISTER_RNG_0(tinyMT)
		REGISTER_RNG_0(sapparot)
		REGISTER_RNG_0(sap16of48)
		REGISTER_RNG_0(sap32of96)
		REGISTER_RNG_0(flea0)
		REGISTER_RNG_0(jsf16)
		REGISTER_RNG_0(tyche)
		REGISTER_RNG_0(tyche16)
		REGISTER_RNG_0(sfc_v1_16)
		REGISTER_RNG_0(sfc_v1_32)
		REGISTER_RNG_0(sfc_v2_16)
		REGISTER_RNG_0(sfc_v2_32)
		REGISTER_RNG_0(sfc_v3_16)
		REGISTER_RNG_0(sfc_v3_32)
		REGISTER_RNG_0(simpleA)
		REGISTER_RNG_0(simpleB)
		REGISTER_RNG_0(simpleC)
		REGISTER_RNG_0(simpleD)
		REGISTER_RNG_0(simpleE)
		REGISTER_RNG_0(simpleF)
		REGISTER_RNG_0(simpleG)
		REGISTER_RNG_0(simpleH)
		REGISTER_RNG_0(simpleI)
		REGISTER_RNG_0(simpleJ)
		REGISTER_RNG_0(trivium_weakenedA)
		REGISTER_RNG_0(trivium_weakenedB)
		REGISTER_RNG_0(triviumishA)
		REGISTER_RNG_0(triviumishB)
		REGISTER_RNG_0(triviumishC)
		REGISTER_RNG_0(triviumishD)
		REGISTER_RNG_0(mo_Lesr32)
		REGISTER_RNG_0(mo_ResrRers32)
		REGISTER_RNG_0(mo_Rers32of64)
		REGISTER_RNG_0(mo_Resr32of64)
		REGISTER_RNG_0(mo_Resdra32of64)
		REGISTER_RNG_0(murmlacish)
		REGISTER_RNG_0(gjishA)
		REGISTER_RNG_0(gjishB)
		REGISTER_RNG_0(gjishC)
		REGISTER_RNG_0(gjishD)
		REGISTER_RNG_0(ara16)
		REGISTER_RNG_0(ara32)
		REGISTER_RNG_0(ara64)
		REGISTER_RNG_0(arx16)
		REGISTER_RNG_0(arx32)
		REGISTER_RNG_0(hara16)
		REGISTER_RNG_0(harx16)
		REGISTER_RNG_0(learx16)
		REGISTER_RNG_0(hlearx16)
		REGISTER_RNG_0(alearx16)
		REGISTER_RNG_0(arac16)
		REGISTER_RNG_0(arac32)
		REGISTER_RNG_0(arxc16)
		REGISTER_RNG_0(lcg32of48_accum8_ADC_hash)
		REGISTER_RNG_0(dmixc16)
		REGISTER_RNG_0(dmixc32)
		REGISTER_RNG_0(tridriven16)
		REGISTER_RNG_0(tridriven32)
		REGISTER_RNG_0(tridriven64)
		REGISTER_RNG_0(didriven64)

		// include/PractRand/RNGs/other/lcgish.h
		RNG_Factories::RNG_factory_index["lcg"] = lcg_factory;
		RNG_Factories::RNG_factory_index["np2lcg"] = np2lcg_factory;
		RNG_Factories::RNG_factory_index["xlcg"] = xlcg_factory;
		RNG_Factories::RNG_factory_index["clcg"] = clcg_factory;
		RNG_Factories::RNG_factory_index["cxlcg"] = cxlcg_factory;
		RNG_Factories::RNG_factory_index["bigbadlcg"] = bigbadlcg_factory;
		RNG_Factories::RNG_factory_index["bblcg"] = bigbadlcg_factory;
		REGISTER_RNG_0(lcg16of32_extended)
		REGISTER_RNG_0(lcg32_extended)
		REGISTER_RNG_0(np2clcg2_32)
		REGISTER_RNG_0(np2clcg2_36)
		REGISTER_RNG_0(np2clcg2_39)
		REGISTER_RNG_0(np2clcg2_45)
		REGISTER_RNG_0(np2clcg2_53)
		REGISTER_RNG_0(np2clcg2_57)
		REGISTER_RNG_0(np2clcg2_60)
		REGISTER_RNG_0(np2clcg2_64)
		REGISTER_RNG_0(np2clcg2_67)
		REGISTER_RNG_0(np2clcg2_70)
		REGISTER_RNG_0(np2clcg3_40)
		REGISTER_RNG_0(np2clcg3_49)
		REGISTER_RNG_0(np2clcg3_58)
		REGISTER_RNG_0(np2clcg3_67)
		REGISTER_RNG_0(pcg32)
		REGISTER_RNG_0(pcg32_norot)
		REGISTER_RNG_0(cmrg32of192)
		REGISTER_RNG_0(xsh_lcg_bad)

		// include/PractRand/RNGs/other/oddball.h
		REGISTER_RNG_0(mmr16)
		REGISTER_RNG_0(mmr32)
		REGISTER_RNG_0(garthy16)
		REGISTER_RNG_0(garthy32)
		REGISTER_RNG_0(binarymult16)
		REGISTER_RNG_0(binarymult32)
		REGISTER_RNG_0(rxmult16)
		REGISTER_RNG_0(multish2x64)
		REGISTER_RNG_0(multish3x32)
		REGISTER_RNG_0(multish4x16)
		REGISTER_RNG_0(mwrca16)
		REGISTER_RNG_0(mwrca32)
		REGISTER_RNG_0(mwrca64)
		REGISTER_RNG_0(mwrcc16)
		REGISTER_RNG_0(mwrcc32)
		REGISTER_RNG_0(mwrcca16)
		REGISTER_RNG_0(mwrcca32)
		REGISTER_RNG_0(mwrcca64)
		REGISTER_RNG_0(old_mwlac16)
		REGISTER_RNG_0(mwlac_varA)
		REGISTER_RNG_0(mwlac_varB)
		REGISTER_RNG_0(mwlac_varC)
		REGISTER_RNG_0(mwlac_varD)
		REGISTER_RNG_0(mwlac_varE)
		REGISTER_RNG_0(mwlac_varF)
		REGISTER_RNG_0(mwc64x)
		REGISTER_RNG_0(mo_Cmfr32)
		REGISTER_RNG_0(mo_Cmr32)
		REGISTER_RNG_0(mo_Cmr32of64)
		REGISTER_RNG_1(murmlac32)
		REGISTER_RNG_0(mulcr16)
		REGISTER_RNG_0(mulcrax8)
		REGISTER_RNG_0(mulcrax16)
		REGISTER_RNG_0(mulcrax32)
		REGISTER_RNG_0(mulcrx16)
		REGISTER_RNG_0(mulcrx32)
		REGISTER_RNG_0(mulcrx64)
		REGISTER_RNG_0(varrotA)
		REGISTER_RNG_0(varrotB)
		REGISTER_RNG_0(varrotC)
		REGISTER_RNG_0(varrotD)
		REGISTER_RNG_0(varrotE)
		REGISTER_RNG_0(varrotF)
		REGISTER_RNG_0(lxwm16)
		REGISTER_RNG_0(lxwm32)
		REGISTER_RNG_0(mrsf16)
		REGISTER_RNG_0(hierarchyA)
		REGISTER_RNG_0(mulcr32)
		REGISTER_RNG_0(mulcr64)

		// include/PractRand/RNGs/other/cbuf.h
		REGISTER_RNG_0(lfsr_medium)
		REGISTER_RNG_0(mm32)
		REGISTER_RNG_0(mm16of32)
		REGISTER_RNG_0(mm32_awc)
		REGISTER_RNG_0(mm16of32_awc)
		REGISTER_RNG_0(mwc4691)
		REGISTER_RNG_0(cbuf_accum)
		REGISTER_RNG_0(cbuf_accum_big)
		REGISTER_RNG_0(cbuf_2accum_small)
		REGISTER_RNG_0(cbuf_2accum)
		REGISTER_RNG_0(dual_cbuf_small)
		REGISTER_RNG_0(dual_cbuf)
		REGISTER_RNG_0(dual_cbuf_big)
		REGISTER_RNG_0(dual_cbufa_small)
		REGISTER_RNG_0(dual_cbuf_accum)
		REGISTER_RNG_0(cbuf3tap_small)
		REGISTER_RNG_0(cbuf3tap)
		REGISTER_RNG_0(cbuf3tap_big)
		REGISTER_RNG_0(cbufa2tap_small)
		REGISTER_RNG_0(cbufa2tap)
		REGISTER_RNG_0(cbufa2tap_big)
		REGISTER_RNG_0(fibmul16of32)
		REGISTER_RNG_0(fibmul32of64)
		REGISTER_RNG_0(fibmulmix16)
		REGISTER_RNG_0(fibmulmix32)
		REGISTER_RNG_0(ranrot32small)
		REGISTER_RNG_0(ranrot32)
		REGISTER_RNG_0(ranrot32big)
		REGISTER_RNG_0(ranrot3tap32small)
		REGISTER_RNG_0(ranrot3tap32)
		REGISTER_RNG_0(ranrot3tap32big)
		REGISTER_RNG_0(ranrot32hetsmall)
		REGISTER_RNG_0(ranrot32het)
		REGISTER_RNG_0(ranrot32hetbig)
		REGISTER_RNG_0(mt19937_unhashed)
		REGISTER_RNG_0(mt19937)
		REGISTER_RNG_1(chacha_weakenedA)
		REGISTER_RNG_1(chacha_weakenedB)

		// include/PractRand/RNGs/other/indirection.h
		REGISTER_RNG_0(rc4)
		REGISTER_RNG_0(rc4_weakenedA)
		REGISTER_RNG_0(rc4_weakenedB)
		REGISTER_RNG_0(rc4_weakenedC)
		REGISTER_RNG_0(rc4_weakenedD)
		REGISTER_RNG_1(ibaa8x)
		REGISTER_RNG_1(ibaa16x)
		REGISTER_RNG_1(ibaa32x)
		REGISTER_RNG_1(isaac32x)
		REGISTER_RNG_1(isaac16x)
		REGISTER_RNG_2(efiix4x)
		REGISTER_RNG_2(efiix8x)
		REGISTER_RNG_1(genindA)
		REGISTER_RNG_1(genindB)
		REGISTER_RNG_1(genindC)
		REGISTER_RNG_1(genindD)
		REGISTER_RNG_1(genindE)
		REGISTER_RNG_1(genindF)

		// include/PractRand/RNGs/other/transform.h
		RNG_Factories::RNG_factory_index["xor"] = _generic_variable_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::Xor>;
		RNG_Factories::RNG_factory_index["add"] = GenericAdd_factory;//auto-detect addition type
		RNG_Factories::RNG_factory_index["add8"] = _generic_variable_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::Add8>;
		RNG_Factories::RNG_factory_index["add16"] = _generic_variable_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::Add16>;
		RNG_Factories::RNG_factory_index["add32"] = _generic_variable_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::Add32>;
		RNG_Factories::RNG_factory_index["add64"] = _generic_variable_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::Add64>;
		RNG_Factories::RNG_factory_index["add_inf"] = _generic_variable_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::AddInfinitive>;
		RNG_Factories::RNG_factory_index["add_infinitive"] = _generic_variable_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::AddInfinitive>;
		RNG_Factories::RNG_factory_index["addInf"] = _generic_variable_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::AddInfinitive>;
		RNG_Factories::RNG_factory_index["BDS"] = BDS_factory;
		RNG_Factories::RNG_factory_index["SShrink"] = SelfShrink_factory;
		RNG_Factories::RNG_factory_index["AddToSeed"] = AddToSeed_factory;
		RNG_Factories::RNG_factory_index["AsUnknown"] = _generic_single_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::ReinterpretAsUnknown>;
		RNG_Factories::RNG_factory_index["As8" ] = _generic_single_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::ReinterpretAs8>;
		RNG_Factories::RNG_factory_index["As16"] = _generic_single_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::ReinterpretAs16>;
		RNG_Factories::RNG_factory_index["As32"] = _generic_single_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::ReinterpretAs32>;
		RNG_Factories::RNG_factory_index["As64"] = _generic_single_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::ReinterpretAs64>;
		RNG_Factories::RNG_factory_index["Discard16to8"] = _generic_single_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::Discard16to8>;
		RNG_Factories::RNG_factory_index["Discard32to8"] = _generic_single_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::Discard32to8>;
		RNG_Factories::RNG_factory_index["Discard64to8"] = _generic_single_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::Discard64to8>;
		RNG_Factories::RNG_factory_index["Discard32to16"] = _generic_single_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::Discard32to16>;
		RNG_Factories::RNG_factory_index["Discard64to16"] = _generic_single_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::Discard64to16>;
		RNG_Factories::RNG_factory_index["Discard64to32"] = _generic_single_parameter_transform_RNG_factory<PractRand::RNGs::Polymorphic::NotRecommended::Discard64to32>;
#undef REGISTER_RNG_0
#undef REGISTER_RNG_1
#undef REGISTER_RNG_2
	}
}
