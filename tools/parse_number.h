#pragma once

#include <charconv>
#include <cstddef>
#include <cstdint>
#include <string_view>
#include <system_error>

//Parses all of str as a base-10 number, ignoring any spaces or tabs around it.
//Returns false and leaves value unchanged if str holds anything else or the number does not fit
//in T.
template<typename T>
bool parse_number(std::string_view str, T& value) {
	while (!str.empty() && (str.front() == ' ' || str.front() == '\t')) str.remove_prefix(1);
	while (!str.empty() && (str.back() == ' ' || str.back() == '\t')) str.remove_suffix(1);
	const char* first = str.data();
	const char* last = first + str.size();
	T result{};
	auto [ptr, ec] = std::from_chars(first, last, result);
	if (ec != std::errc() || ptr != last) {
		return false;
	}
	value = result;
	return true;
}

//Parses str as a hexadecimal seed of up to 128 bits, with an optional "0x" prefix.  Leading
//zeros don't count toward the 32-digit limit.  Returns false and leaves both words unchanged if
//str holds anything else.
inline bool parse_seed(std::string_view str, uint64_t& seed_low, uint64_t& seed_high) {
	if (str.starts_with("0x")) str.remove_prefix(2);
	if (str.empty()) return false;
	while (str.size() > 1 && str.front() == '0') str.remove_prefix(1);
	if (str.size() > 32) return false;
	auto parse_hex = [](std::string_view digits, uint64_t& value) {
		const char* first = digits.data();
		const char* last = first + digits.size();
		auto [ptr, ec] = std::from_chars(first, last, value, 16);
		return ec == std::errc() && ptr == last;
	};
	const std::size_t split = str.size() > 16 ? str.size() - 16 : 0;
	uint64_t low = 0, high = 0;
	if (split && !parse_hex(str.substr(0, split), high)) return false;
	if (!parse_hex(str.substr(split), low)) return false;
	seed_low = low;
	seed_high = high;
	return true;
}
