#include "io.h"
#include <iostream>
namespace delphy {

auto read_fasta(
    std::istream& is,
    const std::function<void(int, std::size_t)>& progress_hook,
    const std::function<void(const std::string&, const Sequence_warning&)>& warning_hook)
    -> std::vector<Fasta_entry> {
  
  auto in_seq = false;
  auto cur_id = std::string{};
  auto cur_seq = Sequence{};
  auto ignore_this_seq = false;
  auto seqs_so_far = 0;

  auto result = std::vector<Fasta_entry>{};
  auto bytes_so_far = std::size_t{0};

  for (auto line = std::string{}; getline(is, line);) {
    bytes_so_far += std::ssize(line) + 1;  // `+ 1` from end-of-line character
    
    if (line.empty()) {
      continue;  // ignore empty lines
    }

    if (line[0] == ';') {
      continue;  // comment line, ignore
    }

    if (line[0] == '>') {
      if (in_seq) {
        if (not ignore_this_seq) {
          result.push_back(Fasta_entry{std::move(cur_id), std::move(cur_seq)});
        }
        ++seqs_so_far;
        progress_hook(seqs_so_far, bytes_so_far);
        cur_seq.clear();
        ignore_this_seq = false;
      }

      // 2025-04-24: We used to find the first space, if any, and treat everything
      // beyond that as a comment (as in https://www.ncbi.nlm.nih.gov/genbank/fastaformat/).
      // However, this has caused no end of complaints as people produce FASTA files with
      // sequence IDs that contain spaces.  Moreover, both BEAST and IQ-Tree
      // read IDs as everything between the '>' and the end of the line.  So from now on,
      // we'll behave like BEAST and IQ-Tree
      auto id_begin = line.begin() + 1;  // + 1 => skip over initial '>'
      auto id_end = line.end();
      while (id_begin < id_end && std::isspace(*id_begin)) { ++id_begin; }
      while (id_begin < id_end && std::isspace(*(id_end-1))) { --id_end; }
      cur_id.assign(id_begin, id_end);

      in_seq = true;
      continue;
    }

    if (!in_seq) {
      // Sequence data preceding an initial identifier line (e.g., '>SeqName') is read
      // into a sequence named ""
      in_seq = true;
    }

    if (not ignore_this_seq) {
      for (auto c : line) {
        if (isspace(c)) {
          continue;  // Ignore spaces and Unix/Mac/DOS line termination nonsense
        }
        
        if (is_valid_seq_letter(c)) {
          cur_seq.push_back(to_seq_letter(c));
        } else {
          ignore_this_seq = true;
          warning_hook(cur_id, Sequence_warnings::Invalid_state{c});
        }
      }
    }
  }
  if (in_seq) {
    if (not ignore_this_seq) {
      result.push_back(Fasta_entry{std::move(cur_id), std::move(cur_seq)});
    }
    ++seqs_so_far;
    progress_hook(seqs_so_far, bytes_so_far);
  }

  return result;
}

}
