//master header, includes everything in PractRand for both
//  practical usage and research...
//  EXCEPT it does not include specific algorithms
//  also it does not include PractRand/RNG_adaptors.h as that includes lots of templated stuff
#include "PractRand_full.h"
//the full version is needed because non-recommended RNGs are supported

//specific RNG algorithms, to produce (pseudo-)random numbers
#include "PractRand/RNGs/all.h"

#include "PractRand/RNGs/other/cbuf.h"
#include "PractRand/RNGs/other/indirection.h"
#include "PractRand/RNGs/other/lcgish.h"
#include "PractRand/RNGs/other/mt19937.h"
#include "PractRand/RNGs/other/oddball.h"
#include "PractRand/RNGs/other/simple.h"
#include "PractRand/RNGs/other/special.h"
#include "PractRand/RNGs/other/transform.h"

//not actually part of the library headers, just some inline code for an abstract factory for PractRand RNG name -> in
#include "RNG_from_name.h"
#include "parse_number.h"

#include "Candidate_RNGs.h"
#include "SeedingTester.h"
#include "dummy_rng.h"

#include <cerrno>
#include <charconv>
#include <cmath>
#include <csignal>     /* signal, sig_atomic_t */
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <iostream>
#include <list>
#include <map>
#include <print>
#include <set>
#include <sstream>
#include <string>
#include <system_error>
#include <vector>


#if 0
bool interpret_seed(const std::string& seedstr, uint64_t& seed) {
	const char* first = seedstr.data();
	const char* last = first + seedstr.size();
	if (seedstr.starts_with("0x")) first += 2;
	auto [ptr, ec] = std::from_chars(first, last, seed, 16);
	return ec == std::errc() && ptr == last;
}
#endif
[[noreturn]] void print_usage() {
	const char* program_name = program_invocation_short_name;
	std::cerr << "usage:\n\t" << program_name << " RNG_name bytes_to_output [128bit_hexadecimal_seed]\n";
	std::cerr << "  example:\n\t" << program_name << " jsf32 16\n";
	std::cerr << "  prints 16 bytes using the jsf32 RNG with a randomly chosen seed, with an \n";
	std::cerr << "    error message if fewer than 16 bytes were successfully outputted.\n";
	std::cerr << "usage:\n\t" << program_name << " RNG_name inf [128bit_hexadecimal_seed]\n";
	std::cerr << "  as above, but it prints indefinitely, with no error message when aborted\n";
	std::cerr << "usage:\n\t" << program_name << " num_rngs_in_set RNG_set\n";
	std::cerr << "  Will print the number of RNGs in a particular list of RNGs.\n";
	std::cerr << "  Supported RNG sets: recommended_rngs, nonrecommended_rngs,\n";
	std::cerr << "    nonrecommended_rngs_simple, nonrecommended_rngs_lcgish,\n";
	std::cerr << "    nonrecommended_rngs_cbuf, nonrecommended_rngs_indirect, and\n";
	std::cerr << "    nonrecommended_rngs_oddball.\n";
	std::cerr << "usage:\n\t" << program_name << " RNG_name name\n";
	std::cerr << "  It prints the result of (RNG)->get_name()\n";
	std::cerr << "  Which is often the same as the RNG_name parameter, but not always.\n";
	std::cerr << "usage:\n\t" << program_name << " --version\n";
	std::cerr << "  Will print the version number.\n";
	std::cerr << "usage:\n\t" << program_name << " --help\n";
	std::cerr << "  Will print this message.  So will any unrecognized command line.\n";
	exit(0);
}

sig_atomic_t signaled = 0;

void signal_handler(int param)
{
	signaled = param;
}

int main(int argc, char** argv) { // NOLINT(bugprone-exception-escape)
	if (argc <= 1) print_usage();
	if (!std::strcmp(argv[1], "-version") || !std::strcmp(argv[1], "--version") || !std::strcmp(argv[1], "-v")) {
		std::println("{} version {}", program_invocation_short_name, PractRand::version_str);
		// arbitrarily declaring the version number of RNG_output to match the version number of PractRand
		std::println("A command line tool for generating a stream of random bytes.");
		std::exit(0);
	}
	if (!std::strcmp(argv[1], "-help") || !std::strcmp(argv[1], "--help") || !std::strcmp(argv[1], "-h")) print_usage();
	if (argc < 3 || argc > 4) print_usage();
	PractRand::initialize_PractRand();
	PractRand::hook_error_handler(PractRand::print_err);

	if (!std::strcmp(argv[1], "num_rngs_in_set")) {
		int n = -1;
		if (!std::strcmp(argv[2], "recommended_rngs")) { n = PractRand::RNG_Sets::num_recommended_rngs; }
		else if (!std::strcmp(argv[2], "nonrecommended_rngs_simple")) { n = PractRand::RNG_Sets::num_nonrecommended_simple; }
		else if (!std::strcmp(argv[2], "nonrecommended_rngs_lcgish")) { n = PractRand::RNG_Sets::num_nonrecommended_lcgish; }
		else if (!std::strcmp(argv[2], "nonrecommended_rngs_cbuf")) { n = PractRand::RNG_Sets::num_nonrecommended_cbuf; }
		else if (!std::strcmp(argv[2], "nonrecommended_rngs_indirect")) { n = PractRand::RNG_Sets::num_nonrecommended_indirect; }
		else if (!std::strcmp(argv[2], "nonrecommended_rngs_oddball")) { n = PractRand::RNG_Sets::num_nonrecommended_oddball; }
		else if (!std::strcmp(argv[2], "nonrecommended_rngs")) { n = PractRand::RNG_Sets::num_nonrecommended; }
		else {
			std::println("unrecognized RNG set name ; options include recommended_rngs, nonrecommended_rngs_simple, nonrecommended_rngs_lcgish, nonrecommended_rngs_cbuf, nonrecommended_rngs_indirect, nonrecommended_rngs_oddball, and nonrecommended_rngs");
			std::exit(1);
		}
		std::println("{}", n);
		std::exit(0);
	}

	RNG_Factories::register_recommended_RNGs();
	RNG_Factories::register_nonrecommended_RNGs();
	RNG_Factories::register_candidate_RNGs();
	RNG_Factories::RNG_factory_index["dummy_rng"] = RNG_Factories::_generic_notrecommended_RNG_factory<dummy_rng>;
	//Seeder_MetaRNG::register_name();
	FastSeeder128_MetaRNG::register_name();
	RecursiveSeed64_MetaRNG::register_name();
	EntropyPool_MetaRNG::register_name();
	std::string errmsg;
	PractRand::RNGs::vRNG* rng = RNG_Factories::create_rng(argv[1], &errmsg);

	if (!rng) {
		if (errmsg.empty()) { std::println(stderr, "RNG_output ERROR: unrecognized RNG name"); print_usage(); }
		else { std::println(stderr, "RNG_output ERROR: RNG_Factories returned error message:\n{}", errmsg); exit(1); }
	}

	double _n = 0;//stays 0 if argv[2] is not a number, such as "name"
	parse_number(argv[2], _n);
	uint64_t n = 0;
	if (_n <= 0 || _n >= 18446744073709551616.0) {
		if (!strcmp(argv[2], "name")) {
			std::println("{}", rng->get_name());
			delete rng;
			exit(0);
		}
		else if (!strcmp(argv[2], "inf")) {
			_n = 0;
			n = 0xFFFFffffFFFFffffULL;
		}
		else {
			std::println(stderr, "RNG_output ERROR: invalid number of output bytes"); print_usage();
		}
	}
	else { n = uint64_t(_n); }

	if (argc == 3) { rng->autoseed(); }
	else {
		uint64_t seed_low = 0, seed_high = 0;
		if (!parse_seed(argv[3], seed_low, seed_high)) {std::println(stderr, "RNG_output ERROR: \"{}\" is not a valid 128 bit hexadecimal seed", argv[3]); std::exit(0);}
		rng->seed(seed_low, seed_high);
	}

	void(*prev_handler)(int) = nullptr;
	prev_handler = signal(SIGINT, signal_handler);  if (prev_handler == SIG_ERR) { std::cerr << "WARNING: Setting signal handler for SIGINT has failed.\n"; }
	prev_handler = signal(SIGTERM, signal_handler); if (prev_handler == SIG_ERR) { std::cerr << "WARNING: Setting signal handler for SIGTERM has failed.\n"; }
#ifdef __linux__
	prev_handler = signal(SIGPIPE, signal_handler); if (prev_handler == SIG_ERR) { std::cerr << "WARNING: Setting signal handler for SIGPIPE has failed.\n"; }
#endif

	constexpr int BUFFER_SIZE = 8;
	//uint64_t buffer[BUFFER_SIZE];
	PractRand::Tests::TestBlock buffer[BUFFER_SIZE];
	while (n && !signaled) {
		//for (int i = 0; i < BUFFER_SIZE; i++) buffer[i] = rng->raw64();
		std::size_t bytes_this_loop = n > (BUFFER_SIZE * PractRand::Tests::TestBlock::SIZE) ? (BUFFER_SIZE * PractRand::Tests::TestBlock::SIZE) : n;
		buffer[0].fill(rng, (bytes_this_loop + PractRand::Tests::TestBlock::SIZE - 1) >> PractRand::Tests::TestBlock::SIZE_L2);
		size_t bytes_written = std::fwrite(&buffer[0], 1, bytes_this_loop, stdout);
		n -= bytes_written;
		if ( bytes_written != bytes_this_loop ) {
			//if (std::ferror(stdout)) std::perror("I/O error when writing to standard output"); // this was generating spurious error messages on windows
			break;
		}
	}
	(void)std::fflush(stdout);
	if (signaled) {
		//std::cerr << "WARNING: Received signal " << signaled << ". Closing the application." << std::endl; // this was generating spurious error messages on linux
	}
	if (n && _n) {
		std::cerr << "RNG_output ERROR: " << uint64_t(_n) << " bytes were requested, but only " << (uint64_t(_n) - n) << " bytes were written.\n";
	}
	delete rng;
	return 0;
}
