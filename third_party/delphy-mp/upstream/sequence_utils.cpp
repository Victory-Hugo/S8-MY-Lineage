#include "dates.h"
#include "sequence_utils.h"

namespace delphy {

auto default_sequence_warning_hook(const std::string& seq_id, const Sequence_warning& warning) -> void {
  auto msg = std::string{
    std::visit(estd::overloaded{
      [](const Sequence_warnings::No_valid_date&) -> std::string {
        return "Sequence ignored because its exact date could not be determined "
            "(no ambiguity is allowed for now, use YYYY-MM-DD format)";
      },
      [](const Sequence_warnings::Ambiguity_precision_loss& w) -> std::string {
        return absl::StrFormat("ambiguous state %c at site %d changed to N", to_char(w.original_state), w.site+1);
      },
      [](const Sequence_warnings::Invalid_state& w) -> std::string {
        return absl::StrFormat("invalid state '%c'", w.state_letter);
      },
      [](const Sequence_warnings::Invalid_gap& w) -> std::string {
        return absl::StrFormat("invalid gap from %d to %d", w.start_site+1, w.end_site+1);
      },
      [](const Sequence_warnings::Invalid_mutation& w) -> std::string {
        return absl::StrFormat("invalid mutation from %c to %c at site %d", to_char(w.from), to_char(w.to), w.site+1);
      }
    }, warning)
  };
  std::cerr << absl::StreamFormat("WARNING (sequence '%s'): %s\n", seq_id, msg);
}

auto calculate_delta_from_reference(
    const std::string& seq_id,
    const Sequence& seq,
    const Real_sequence& ref_seq,
    const std::function<void(const std::string&, const Sequence_warning&)>& warning_hook)
    -> Delta_from_reference {
  
  if (std::ssize(seq) != std::ssize(ref_seq)) {
    throw std::invalid_argument(absl::StrFormat(
        "calculate_delta_from_reference(): seq (%d bases) and ref_seq (%d bases) differ in size",
        std::ssize(seq), std::ssize(ref_seq)));
  }
  
  auto result = Delta_from_reference{};

  auto L = static_cast<Site_index>(std::ssize(seq));
  for (auto l = Site_index{0}; l != L; ++l) {
    if (is_ambiguous(seq[l])) {
      if (seq[l] != Seq_letters::N) {
        warning_hook(seq_id,  // No sequence ID known
                     Sequence_warnings::Ambiguity_precision_loss{
                       .original_state = seq[l],
                       .site = l
                     });
      }
      result.missations.insert(Missation{l, ref_seq[l]}, ref_seq);
    } else {
      auto from = ref_seq[l];
      auto to = to_real_seq_letter(seq[l]);
      if (from != to) { result.seq_deltas.push_back({l, from, to}); }
    }
  }

  return result;
}

}
