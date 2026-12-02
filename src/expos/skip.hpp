#pragma once

#include <cstdint>
#include <string>
#include <string_view>

// --- EXPOS_SKIP vocabulary --- //

// Why expos produced no value for something.


// A record that cannot be analysed at all.
enum class RecordSkipReason : uint8_t { notBiallelic, complex };

// A statistic that could not be computed for an otherwise analysable record.
enum class StatSkipReason : uint8_t {
  insufficientSupport,
  insufficientBackground,
  heterogeneousReadLength,
  readLengthUnverified,
  zeroVariance,
  referenceTooShort,
  referenceHasN
};

std::string_view to_string (RecordSkipReason reason);
std::string_view to_string (StatSkipReason reason);

inline constexpr std::string_view SCOPE_RECORD = "record";

// One EXPOS_SKIP entry. Built with make_ factories
struct Skip {
  std::string_view scope;
  std::string_view reason;
};

inline bool operator== (const Skip& a, const Skip& b)
{
  return a.scope == b.scope && a.reason == b.reason;
}

Skip make_record_skip (RecordSkipReason reason);
Skip make_stat_skip (
    std::string_view statId, StatSkipReason reason
);

// format for info field
std::string to_info_format (const Skip& skip);
