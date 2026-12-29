// Copyright (c) 2002-present, The OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer:  $
// $Authors:  $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/ID/PROSE/ProSEPEFF.h>

#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CHEMISTRY/ModifiedPeptideGenerator.h>
#include <OpenMS/CHEMISTRY/ProteaseDigestion.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CHEMISTRY/Residue.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/FORMAT/PEFFFile.h>
#include <OpenMS/MATH/MathFunctions.h>

#include <OpenMS/CONCEPT/Exception.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <mutex>
#include <numeric>
#include <set>
#include <sstream>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

namespace OpenMS
{
  const std::string& ProSEPEFF::variantMetaValue()
  {
    static const std::string name = "PEFF_variants";
    return name;
  }

  std::string ProSEPEFF::kindName(const VariantKind kind)
  {
    switch (kind)
    {
      case VariantKind::SIMPLE: return "simple";
      case VariantKind::STOP_GAIN: return "stop_gain";
      case VariantKind::COMPLEX: return "complex";
    }
    return "simple";
  }

  std::vector<ProSEPEFF::EquivalentSubstitution> ProSEPEFF::referenceEquivalentSubstitutions(const StringList& modifications)
  {
    std::vector<EquivalentSubstitution> out;
    if (modifications.empty()) { return out; }
    static const std::string residues = "ACDEFGHIKLMNPQRSTVWY";
    const ResidueDB* rdb = ResidueDB::getInstance();
    const ModifiedPeptideGenerator::MapToResidueType mods = ModifiedPeptideGenerator::getModifications(modifications);
    for (const auto& [mod, modified] : mods.val)
    {
      const char origin = mod->getOrigin();
      const Residue* variant = origin == '\0' ? nullptr : rdb->getResidue(static_cast<unsigned char>(origin));
      if (variant == nullptr) { continue; } // (terminal modifications without a residue)
      const EmpiricalFormula formula = variant->getFormula(Residue::Internal) + mod->getDiffFormula();
      for (const char r : residues)
      {
        if (r == origin) { continue; }
        const Residue* reference = rdb->getResidue(static_cast<unsigned char>(r));
        if (reference != nullptr && reference->getFormula(Residue::Internal) == formula)
        {
          out.push_back({origin, r, mod->getFullId()});
        }
      }
    }
    std::sort(out.begin(), out.end(), [](const EquivalentSubstitution& a, const EquivalentSubstitution& b)
              { return std::tie(a.variant, a.reference, a.modification) < std::tie(b.variant, b.reference, b.modification); });
    return out;
  }

  const std::string& ProSEPEFF::windowSeparator()
  {
    static const std::string separator = "_VAR_";
    return separator;
  }

  namespace
  {
    // Whether @p c is the letter of a residue of known mass (as the fragment index can index it)
    bool isIndexableResidue(const char c)
    {
      if (c < 'A' || c > 'Z') { return false; }
      const Residue* residue = ResidueDB::getInstance()->getResidue(static_cast<unsigned char>(c));
      return residue != nullptr && !residue->getFormula().isEmpty();
    }

    // The starts of the cleavage segments of @p sequence (ascending, starting with 0): the positions an enzyme cuts before
    void cleavageSites(const ProteaseDigestion& segments, const std::string_view sequence, std::vector<Size>& sites)
    {
      sites.clear();
      std::vector<std::pair<Size, Size>> spans;
      segments.digestUnmodified(sequence, spans, 1, 0);
      sites.reserve(spans.size() + 1);
      sites.push_back(0);
      for (const std::pair<Size, Size>& span : spans)
      {
        if (span.first > 0) { sites.push_back(span.first); }
      }
      std::sort(sites.begin(), sites.end());
      sites.erase(std::unique(sites.begin(), sites.end()), sites.end());
    }

    // The largest site <= @p position (0 if none)
    Size siteAtOrBefore(const std::vector<Size>& sites, const Size position)
    {
      const auto it = std::upper_bound(sites.begin(), sites.end(), position);
      return it == sites.begin() ? 0 : *std::prev(it);
    }

    // The smallest site >= @p position (@p length if none)
    Size siteAtOrAfter(const std::vector<Size>& sites, const Size position, const Size length)
    {
      const auto it = std::lower_bound(sites.begin(), sites.end(), position);
      return it == sites.end() ? length : *it;
    }

    // The smallest site > @p position (@p length if none)
    Size siteAfter(const std::vector<Size>& sites, const Size position, const Size length)
    {
      const auto it = std::upper_bound(sites.begin(), sites.end(), position);
      return it == sites.end() ? length : *it;
    }

    // Mass shifts closer than this are not told apart by the search: 10 ppm of a peptide of 2,000 Da
    constexpr double SHIFT_TOLERANCE = 0.02;
    // Mass shifts closer than this are the same
    constexpr double SAME_SHIFT = 0.001;
    // A peptide this close to the composition of the reference peptide matches spectra of it with a precursor mass error (Q ->
    // K: 0.036 Da)
    constexpr double NEARLY_REFERENCE = 0.05;

    // Up to this length (residues), a cleavage segment is about as long as the peptides of a variant that cuts it
    constexpr Size SHORT_SEGMENT = 15;

    constexpr double NO_MATCH = -std::numeric_limits<double>::infinity();

    // The score that ranks the loci: the matched prefix and suffix ions over the square root of the peptide length. The
    // search engine score grows with the length, so that chance matches of long peptides rank above short variant peptides.
    // Hits without these annotations (annotate:PSM): the search engine score.
    double locusScore(const PeptideIdentification& id, const PeptideHit& hit)
    {
      const std::string &prefix = Constants::UserParam::MATCHED_PREFIX_IONS, &suffix = Constants::UserParam::MATCHED_SUFFIX_IONS;
      if (hit.metaValueExists(prefix) && hit.metaValueExists(suffix) && !hit.getSequence().empty())
      {
        return (static_cast<double>(hit.getMetaValue(prefix)) + static_cast<double>(hit.getMetaValue(suffix)))
               / std::sqrt(static_cast<double>(hit.getSequence().size()));
      }
      return id.isHigherScoreBetter() ? hit.getScore() : -hit.getScore();
    }

    std::string withoutI(std::string sequence)
    {
      std::replace(sequence.begin(), sequence.end(), 'I', 'L');
      return sequence;
    }

    // The proteins and variants of Settings::targets
    class Targets
    {
    public:
      explicit Targets(const StringList& targets)
      {
        for (const std::string& target : targets)
        {
          // "<protein>:<variant>", with a variant as "G12D", "12D" or "Q13*"; otherwise all of it is a protein ("sp:P01116")
          const Size colon = target.rfind(':');
          std::string variant = colon == std::string::npos ? "" : target.substr(colon + 1);
          const Size digits = (!variant.empty() && std::isalpha(static_cast<unsigned char>(variant[0]))) ? 1 : 0;
          const Size last = variant.find_first_not_of("0123456789", digits);
          const bool is_variant = last != std::string::npos && last > digits && last + 1 == variant.size()
                                  && (variant[last] == '*' || std::isalpha(static_cast<unsigned char>(variant[last])));
          if (is_variant) { wanted_[target.substr(0, colon)].emplace(variant, target); }
          else { wanted_[target].emplace("", target); }
          missing_.insert(target);
        }
      }

      // The targets of the entry, by its identifier and the parts of it: variant ("": the protein) -> target
      using Variants = std::multimap<std::string, std::string>;
      Variants find(const std::string& identifier) const
      {
        Variants variants;
        const auto add = [&](const std::string& name)
        {
          if (const auto it = wanted_.find(name); it != wanted_.end()) { variants.insert(it->second.begin(), it->second.end()); }
        };
        if (wanted_.empty()) { return variants; }
        add(identifier);
        for (Size begin = 0; begin < identifier.size();)
        {
          const Size end = std::min(identifier.find_first_of("|:", begin), identifier.size());
          if (end - begin < identifier.size()) { add(identifier.substr(begin, end - begin)); }
          begin = end + 1;
        }
        return variants;
      }

      // Whether a variant of an entry with the targets @p variants is wanted, given its names (e.g. "G12D", "12D")
      bool contains(const Variants& variants, const std::vector<std::string>& names)
      {
        bool found = variants.count("") > 0;
        for (auto [it, end] = variants.equal_range(""); it != end; ++it) { missing_.erase(it->second); }
        for (const std::string& name : names)
        {
          for (auto [it, end] = variants.equal_range(name); it != end; ++it)
          {
            missing_.erase(it->second);
            found = true;
          }
        }
        return found;
      }

      bool empty() const { return wanted_.empty(); }
      const std::set<std::string>& missing() const { return missing_; } // those without any annotated variant

    private:
      std::unordered_map<std::string, Variants> wanted_; // by protein
      std::set<std::string> missing_;
    };
  }

  struct ProSEPEFF::Scores
  {
    std::mutex mutex;
    std::vector<std::pair<double, double>> best; // per locus: its variants, its nulls
  };

  Size ProSEPEFF::addVariantWindows(std::vector<FASTAFile::FASTAEntry>& db, const Settings& settings)
  {
    const bool whole_proteins = settings.peptide_max_length == 0 || settings.enzyme == EnzymaticDigestion::NoCleavage;
    // decoys per cleavage segment, in place (DecoyGenerator::reversePeptides(), keep_termini); 'unspecific cleavage' has
    // no segments and 'no cleavage' a single one: the decoy of an entry is then the entry reversed
    const bool segment_decoys = settings.segment_decoys && settings.enzyme != EnzymaticDigestion::UnspecificCleavage
                                && settings.enzyme != EnzymaticDigestion::NoCleavage;
    // residues beyond the changed ones: a peptide (at most peptide_max_length residues) that overlaps them ends inside
    const Size margin = settings.peptide_max_length + 1;

    ProteaseDigestion segments; // cleavage segments (no missed cleavage)
    if (segment_decoys)
    {
      segments.setEnzyme(settings.enzyme);
      segments.setMissedCleavages(0);
      segments.setSpecificity(EnzymaticDigestion::SPEC_FULL);
    }

    std::unordered_set<std::string> identifiers;
    identifiers.reserve(db.size());
    for (const FASTAFile::FASTAEntry& entry : db) { identifiers.insert(entry.identifier); }

    // the substitutions that a searched modification of the variant residue turns into the reference
    const std::vector<EquivalentSubstitution> fixed_equivalent = referenceEquivalentSubstitutions(settings.fixed_modifications);
    const std::vector<EquivalentSubstitution> variable_equivalent = referenceEquivalentSubstitutions(settings.variable_modifications);
    // the substitutions that a modification of the reference residue imitates (same composition)
    StringList imitating = settings.variable_modifications;
    for (const char* deamidation : {"Deamidated (N)", "Deamidated (Q)"})
    {
      if (std::find(imitating.begin(), imitating.end(), deamidation) == imitating.end()) { imitating.push_back(deamidation); }
    }
    const std::vector<EquivalentSubstitution> imitated = referenceEquivalentSubstitutions(imitating);
    // residue masses with the fixed modifications (0: no residue of known mass), and the mass shifts of the modifications
    // that a spectrum may have without being a variant: the searched variable ones and deamidation
    std::array<double, 128> mass{};
    std::array<std::vector<double>, 128> modified_by;
    for (char c = 'A'; c <= 'Z'; ++c)
    {
      if (isIndexableResidue(c)) { mass[c] = ResidueDB::getInstance()->getResidue(static_cast<unsigned char>(c))->getMonoWeight(Residue::Internal); }
    }
    const auto residue_modifications = [](const StringList& names)
    {
      std::vector<const ResidueModification*> modifications;
      if (names.empty()) { return modifications; }
      for (const auto& entry : ModifiedPeptideGenerator::getModifications(names).val)
      {
        const char origin = entry.first->getOrigin();
        if (entry.first->getTermSpecificity() == ResidueModification::ANYWHERE && origin >= 'A' && origin <= 'Z') { modifications.push_back(entry.first); }
      }
      return modifications;
    };
    for (const ResidueModification* mod : residue_modifications(settings.fixed_modifications)) { mass[mod->getOrigin()] += mod->getDiffMonoMass(); }
    if (!settings.fixed_modifications.empty())
    {
      for (const auto& entry : ModifiedPeptideGenerator::getModifications(settings.fixed_modifications).val) { fixed_modifications_.insert(entry.first->getFullId()); }
    }
    for (const ResidueModification* mod : residue_modifications(imitating)) { modified_by[mod->getOrigin()].push_back(mod->getDiffMonoMass()); }

    if (settings.nulls > 0 && !segment_decoys)
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "database:peff_nulls (candidates among the variants) needs an enzyme with specific or semi-specific digestion: the nulls "
        "of a variant are other substitutions of its peptide between two cleavage sites.");
    }
    // The cleavage segments with annotated variants (I = L): the entry and position of the first one that is searched, all
    // mass shifts annotated for it, and the loci to test
    struct Segment
    {
      Size entry, start;
      std::string residues;
      std::vector<double> annotated;
      std::vector<Size> loci;
    };
    std::vector<Segment> annotated_segments;
    // For the nulls of each locus: the entry and start of its segment in every protein with other neighbouring segments
    // (by the stretch around it and the position in it), and whether a variant of it adds a cleavage site
    struct Surroundings
    {
      std::map<std::pair<std::string, Size>, std::pair<Size, Size>> places;
      bool adds_site = false;
    };
    std::vector<Surroundings> surroundings;
    std::unordered_map<std::string, Size> segment_index;
    Targets targets(settings.targets);

    static const std::string simple_key = "\\VariantSimple=";
    static const std::string complex_key = "\\VariantComplex=";
    std::vector<FASTAFile::FASTAEntry> windows;
    Size skipped = 0, complex_skipped = 0;
    std::vector<Size> sites, local_sites;
    const auto record = [this](const std::string& protein, Size position, char reference, const std::string& variant,
                               VariantKind kind, const std::string& reason, const std::string& window)
    {
      VariantStatus status;
      status.protein = protein;
      status.position = position;
      status.reference = reference;
      status.variant = variant;
      status.kind = kind;
      status.searched = reason.empty();
      status.reason = reason;
      status.window = window;
      status_.push_back(std::move(status));
    };
    ProteaseDigestion search_digestion;
    if (settings.segment_decoys)
    {
      search_digestion.setEnzyme(settings.enzyme);
      search_digestion.setSpecificity(settings.full_specificity ? EnzymaticDigestion::SPEC_FULL : EnzymaticDigestion::SPEC_SEMI);
      search_digestion.setMissedCleavages(settings.missed_cleavages);
    }
    const auto in_range = [&](const Size length)
    {
      return length >= settings.peptide_min_length && (settings.peptide_max_length == 0 || length <= settings.peptide_max_length);
    };
    // Whether @p accept is true for a peptide [first, last) of @p sequence (from @p shift on in its protein) that the search
    // indexes: specificity, missed cleavages, length range, residues of known mass. (Not for a non-specific digestion.)
    const auto anyPeptide = [&](const std::string& sequence, const Size shift, const auto& accept)
    {
      std::vector<std::pair<Size, Size>> spans; // (start, length)
      search_digestion.digestUnmodified(sequence, spans, 1, 0);
      return std::any_of(spans.begin(), spans.end(), [&](const std::pair<Size, Size>& span)
      {
        const auto [first, length] = span;
        const bool without_met = settings.clip_nterm_methionine && shift + first == 0 && sequence[0] == 'M' && length > 1;
        return (in_range(length) || (without_met && in_range(length - 1))) && accept(first, first + length)
               && std::all_of(sequence.begin() + first, sequence.begin() + first + length, [&](const char c)
                              { return c >= 'A' && c <= 'Z' && mass[c] > 0.0; });
      });
    };
    // Whether a searched peptide of the window (@p sequence) is changed by the variant: it holds the variant residue, or it
    // is none of the protein (whose cleavage sites are @p sites) because of its ends. (Whether another protein has the same
    // peptide matters when the hits are mapped: such a hit is none of the variant, mapToParents(). For one that has it with I and
    // L exchanged, see excludedPeptides().)
    const auto hasOwnPeptide = [&](const std::string& sequence, const Window& window, const std::string& protein, const bool stop)
    {
      // non-specific: the protein has every peptide that ends before a stop codon
      if (!settings.segment_decoys || settings.enzyme == EnzymaticDigestion::UnspecificCleavage) { return !stop; }
      return anyPeptide(sequence, window.shift, [&](const Size first, const Size last)
      {
        const auto protein_site = [&](const Size p) { return p == protein.size() || std::binary_search(sites.begin(), sites.end(), p); };
        const bool without_met = settings.clip_nterm_methionine && window.shift + first == 1 && protein[0] == 'M';
        const bool begins = without_met || protein_site(window.shift + first), ends = protein_site(window.shift + last);
        return (!stop && first <= window.position && window.position < last)
               || !(settings.full_specificity ? begins && ends : begins || ends);
      });
    };
    // The cleavage sites around position @p v of @p protein, with residue @p c there
    const auto sitesAround = [&](const std::string& protein, const Size v, const char c, std::vector<Size>& around)
    {
      const Size lo = v >= 6 ? v - 6 : 0;
      std::string stretch = protein.substr(lo, std::min(protein.size(), v + 8) - lo);
      stretch[v - lo] = c;
      cleavageSites(segments, stretch, around);
    };
    // The stretch [first, second) of a protein of length @p length that holds every peptide that overlaps the segment at
    // @p start: missed_cleavages + 1 segments on each side
    const auto stretchAround = [&](const Size start, const Size length) -> std::pair<Size, Size>
    {
      const Size index = static_cast<Size>(std::lower_bound(sites.begin(), sites.end(), start) - sites.begin());
      const Size end = index + settings.missed_cleavages + 2;
      return {sites[index - std::min(index, settings.missed_cleavages + 1)], end < sites.size() ? sites[end] : length};
    };

    // Adds the window of the substitution of residue @p v (0-based) of @p protein by @p alt, or of a stop codon there, and
    // returns its identifier; empty without a peptide of its own (then nothing is added). @p sites are those of the protein.
    const auto appendWindow = [&](const std::string& identifier, const std::string& protein, const Size v, const char alt,
                                  const bool stop, const std::string& variant, const std::string& separator)
    {
      const Size L = protein.size();
      const char ref = static_cast<char>(std::toupper(static_cast<unsigned char>(protein[v])));
      // the variant protein ends before a stop codon: its new C-terminus is a protein terminus
      const Size variant_length = stop ? v : L;

      // The residues the variant can change in the target. A substitution: the variant, the residue before and the
      // two after it. A cleavage site depends on the residues around it (ProteaseDB rules look at most two residues
      // back and one ahead), so the variant may add or remove the sites before and after it and the one after the next
      // residue: the peptides that end or start there overlap these residues. A stop codon: the last residue, i.e. the
      // peptides that end at the new C-terminus (the protein is the same up to there).
      const Size r0 = v > 0 ? v - 1 : 0;
      const Size r1 = stop ? v : std::min(L, v + 3);

      // The protein positions the decoy of the window may change. Decoys per segment keep the residues of each segment
      // in place, reordered within it: the segments that hold the changed residues, with and without the variant (a stop
      // codon: the last segment, which reversePeptides() reverses as a whole). Otherwise the decoy is the window
      // reversed, and the changed residues mirrored (below).
      std::pair<Size, Size> decoy_changed{r0, r1};
      if (segment_decoys && stop)
      {
        decoy_changed = {siteAtOrBefore(sites, r0), v}; // (the sites before the stop are those of the protein)
      }
      else if (segment_decoys)
      {
        // The cleavage sites with the variant: those of the protein, except next to the variant, where they are taken
        // from a digest of the stretch around it (sites v..v+2 can change; with a margin of two on each side)
        const Size lo = v >= 6 ? v - 6 : 0;
        const Size hi = std::min(L, v + 8);
        std::string stretch = protein.substr(lo, hi - lo);
        stretch[v - lo] = alt;
        cleavageSites(segments, stretch, local_sites);
        const Size changed_first = v >= 2 ? v - 2 : 0, changed_last = v + 4;
        // with the variant: the last site <= r0 and the first site > r1 - 1 (r0, r1 - 1 lie in [changed_first, changed_last])
        Size before = changed_first > 0 ? siteAtOrBefore(sites, changed_first - 1) : 0;
        Size after = siteAfter(sites, changed_last, L);
        for (Size site : local_sites)
        {
          const Size p = site + lo;
          if (p < changed_first || p > changed_last || (p == lo && lo > 0) || p >= hi) { continue; }
          if (p <= r0) { before = std::max(before, p); }
          if (p >= r1) { after = std::min(after, p); }
        }
        decoy_changed.first = std::min(siteAtOrBefore(sites, r0), before);
        decoy_changed.second = std::max(siteAfter(sites, r1 - 1, L), after);
      }

      Size a = 0, b = variant_length; // the window [a, b) of the protein
      if (!whole_proteins && segment_decoys)
      {
        // the margin beyond the changed residues, at cleavage sites, and one more segment at the end (a stop codon:
        // the window ends at the new C-terminus)
        const Size changed_begin = std::min(r0, decoy_changed.first);
        const Size changed_end = std::max(r1, decoy_changed.second);
        a = changed_begin > margin ? siteAtOrBefore(sites, changed_begin - margin) : 0;
        if (!stop)
        {
          b = siteAtOrAfter(sites, changed_end + margin, L);
          if (b < L) { b = siteAfter(sites, b, L); }
        }
        while (a > 0 && protein[a] == 'M') { a = siteAtOrBefore(sites, a - 1); }
      }
      else if (!whole_proteins)
      {
        a = r0 > margin ? r0 - margin : 0;
        if (!stop) { b = std::min(L, r1 + margin); }
        while (a > 0 && protein[a] == 'M') { --a; }
      }

      FASTAFile::FASTAEntry window;
      window.identifier = identifier + separator + variant;
      for (Size n = 2; identifiers.count(window.identifier) > 0; ++n)
      {
        window.identifier = identifier + separator + variant + "_" + StringUtils::toStr(n);
      }
      window.sequence = protein.substr(a, b - a);
      if (!stop) { window.sequence[v - a] = alt; }
      window.description = "variant " + variant + " of " + identifier + " (residues " + StringUtils::toStr(a + 1)
                           + "-" + StringUtils::toStr(b) + (stop ? ", truncated)" : ")");

      Window info;
      info.parent = identifier;
      info.shift = a;
      info.length = b - a;
      info.region = {r0 - a, r1 - a};
      info.variant = variant;
      info.position = v - a;
      info.mass_shift = stop ? 0.0 : mass[alt] - mass[ref];
      if (settings.peptide_min_length > 0 && !hasOwnPeptide(window.sequence, info, protein, stop)) { return std::string(); }
      identifiers.insert(window.identifier);
      (*regions_)[window.identifier] = info.region;
      if (!stop)
      {
        for (const EquivalentSubstitution& e : variable_equivalent)
        {
          if (e.variant == alt && e.reference == ref) { (*exclusions_)[window.identifier].emplace_back(v - a, e.modification); }
        }
      }
      // the decoy's region, kept until addDecoys() (by the target's identifier)
      Window decoy = info;
      decoy.decoy = true;
      if (segment_decoys)
      {
        // in place: the residues at the protein decoy's positions
        decoy.region = {decoy_changed.first - a, decoy_changed.second - a};
      }
      else
      {
        // the decoy of the window is the window reversed: a stretch of the protein's reversed decoy
        // (a decoy that keeps the protein's initial M in place has the reversed rest after it; a window that does not
        // start the protein does not start with M, so it keeps nothing)
        const bool protein_keeps_met = settings.clip_nterm_methionine && L > 1 && protein[0] == 'M';
        decoy.shift = L - b + ((protein_keeps_met && a > 0) ? 1 : 0);
        decoy.region = {info.length - info.region.second, info.length - info.region.first};
      }
      pending_decoys_.emplace(window.identifier, std::move(decoy));
      windows_.emplace(window.identifier, std::move(info));
      windows.push_back(std::move(window));
      return windows.back().identifier;
    };

    const Size n_entries = db.size();
    for (Size i = 0; i < n_entries; ++i)
    {
      // (fast path for entries without variants)
      if (db[i].description.find(simple_key) == std::string::npos && db[i].description.find(complex_key) == std::string::npos)
      {
        continue;
      }
      const PEFFEntry peff = PEFFFile::parseFASTAEntry(db[i]);
      const std::string& protein = db[i].sequence;
      const std::string& identifier = db[i].identifier;
      const Size L = protein.size();
      const Targets::Variants wanted = targets.find(identifier);
      for (const PEFFVariantComplex& complex : peff.complex_variants)
      {
        if (!targets.empty() && !targets.contains(wanted, {})) { continue; }
        // e.g. "120-122|AG", "120-122|" (a deletion)
        record(identifier, complex.start_position, '\0', StringUtils::toStr(complex.start_position) + "-"
               + StringUtils::toStr(complex.end_position) + "|" + complex.replacement, VariantKind::COMPLEX, "complex_not_supported", "");
        ++complex_skipped;
      }
      if (peff.simple_variants.empty()) { continue; }
      if (segment_decoys) { cleavageSites(segments, protein, sites); }
      else { sites.assign(1, 0); }

      std::set<std::pair<Size, char>> seen;
      for (const PEFFVariantSimple& simple : peff.simple_variants)
      {
        const char alt = static_cast<char>(std::toupper(static_cast<unsigned char>(simple.variant_aa)));
        const bool stop = alt == '*';
        const bool in_range = simple.position > 0 && simple.position <= L;
        const char ref = in_range ? static_cast<char>(std::toupper(static_cast<unsigned char>(protein[simple.position - 1]))) : '?';
        // residue (as in the database), 1-based protein position, variant residue ('*': stop codon), e.g. "R175H", "Q13*"
        const std::string variant = (in_range ? std::string(1, protein[simple.position - 1]) : std::string())
                                    + StringUtils::toStr(simple.position) + std::string(1, alt);
        if (!seen.emplace(simple.position, alt).second) { continue; } // repeated
        // The segment and mass shift of a substitution, also of one that is not searched: it may be in the sample, so no null
        // of the segment gets its mass
        const Size v = simple.position - 1; // 0-based
        const bool substitution = in_range && !stop && isIndexableResidue(alt) && isIndexableResidue(ref) && alt != ref;
        const double shift = substitution ? mass[alt] - mass[ref] : 0.0;
        Segment* segment = nullptr;
        Size segment_position = 0;
        if (substitution && segment_decoys)
        {
          const Size start = siteAtOrBefore(sites, v);
          const std::string residues = protein.substr(start, siteAfter(sites, v, L) - start);
          const auto [entry, added] = segment_index.emplace(withoutI(residues), annotated_segments.size());
          if (added) { annotated_segments.push_back({i, start, residues, {}, {}}); }
          segment = &annotated_segments[entry->second];
          segment->annotated.push_back(shift);
          segment_position = v - start;
        }
        if (!targets.empty() && !targets.contains(wanted, {variant, StringUtils::toStr(simple.position) + std::string(1, alt)})) { continue; }
        std::string reason;
        if (!in_range) { reason = "out_of_range"; }
        else if (!stop && (!isIndexableResidue(alt) || !isIndexableResidue(ref))) { reason = "unknown_residue"; }
        else if (alt == ref) { reason = "same_as_reference"; }
        else if (stop && simple.position == 1) { reason = "stop_at_first_residue"; }
        else if (std::any_of(fixed_equivalent.begin(), fixed_equivalent.end(),
                             [&](const EquivalentSubstitution& e) { return e.variant == alt && e.reference == ref; }))
        {
          reason = "equivalent_to_reference"; // (every peptide with the variant residue has the reference's composition)
        }
        else if ((ref == 'I' && alt == 'L') || (ref == 'L' && alt == 'I')) { reason = "isobaric_to_reference"; }
        else if (std::any_of(imitated.begin(), imitated.end(),
                             [&](const EquivalentSubstitution& e) { return e.variant == ref && e.reference == alt; }))
        {
          reason = "equivalent_to_modified_reference"; // (e.g. N -> D: every spectrum of the variant is one of the deamidated N)
        }
        if (!reason.empty())
        {
          record(identifier, simple.position, in_range ? ref : '\0', variant, stop ? VariantKind::STOP_GAIN : VariantKind::SIMPLE,
                 reason, "");
          ++skipped;
          continue;
        }
        const std::string window = appendWindow(identifier, protein, v, alt, stop, variant, windowSeparator());
        record(identifier, simple.position, ref, variant, stop ? VariantKind::STOP_GAIN : VariantKind::SIMPLE,
               window.empty() ? "no_distinguishing_peptide" : "", window);
        if (window.empty())
        {
          ++skipped;
          continue;
        }
        if (stop) { continue; }
        VariantStatus& status = status_.back();
        status.shift = shift;
        status.modification_shift = mass[alt] - ResidueDB::getInstance()->getResidue(static_cast<unsigned char>(ref))->getMonoWeight(Residue::Internal);
        if (segment == nullptr) { continue; }
        // its locus: the segment with this mass shift
        const auto same = std::find_if(segment->loci.begin(), segment->loci.end(), [&](const Size k)
                                       { return std::fabs(loci_[k].shift - shift) < SAME_SHIFT; });
        const Size locus = same == segment->loci.end() ? loci_.size() : *same;
        if (locus == loci_.size())
        {
          if (segment->loci.empty())
          {
            segment->entry = i;
            segment->start = v - segment_position;
          }
          segment->loci.push_back(locus);
          loci_.push_back({segment->residues, shift, {}, 0});
          surroundings.emplace_back();
        }
        if (settings.nulls > 0)
        {
          const auto [first, last] = stretchAround(v - segment_position, L);
          surroundings[locus].places.emplace(std::make_pair(protein.substr(first, last - first), v - segment_position - first),
                                             std::make_pair(i, v - segment_position));
          std::vector<Size> with_variant;
          sitesAround(protein, v, ref, local_sites);
          sitesAround(protein, v, alt, with_variant);
          surroundings[locus].adds_site = surroundings[locus].adds_site || with_variant.size() > local_sites.size();
          // whether a searched peptide can count for its score (mapToParents()): one with the variant residue, at its end if the
          // variant is nearly the reference
          const Size position = windows_.at(window).position;
          const bool only_at_end = std::fabs(shift) < NEARLY_REFERENCE;
          loci_[locus].testable = loci_[locus].testable || settings.peptide_min_length == 0
            || anyPeptide(windows.back().sequence, windows_.at(window).shift, [&](const Size begin, const Size end)
                          { return begin <= position && (only_at_end ? position + 1 == end : position < end); });
        }
        loci_[locus].variants.push_back(status_.size() - 1);
        status.locus = static_cast<Int>(locus);
        status.segment_position = segment_position;
        windows_.at(window).locus = status.locus;
      }
    }
    const Size n_variant_windows = windows.size();
    Size untested = 0; // loci
    if (settings.nulls > 0)
    {
      nulls_ = settings.nulls;
      scores_ = std::make_shared<Scores>();
      scores_->best.assign(loci_.size(), {NO_MATCH, NO_MATCH});
      Math::RandomShuffler shuffler(42); // (fixed: the same nulls in every search of a database)
      std::vector<Size> reference_sites, mutated_sites;
      for (Segment& segment : annotated_segments)
      {
        untested += std::erase_if(segment.loci, [this](const Size locus) { return !loci_[locus].testable; });
        if (segment.loci.empty()) { continue; }
        const std::string& protein = db[segment.entry].sequence;
        cleavageSites(segments, protein, sites);
        const auto [first, last] = stretchAround(segment.start, protein.size());
        std::string stretch = protein.substr(first, last - first);
        // whether a searched peptide of the stretch holds the residue at protein position p (else no spectrum can match a null
        // there, and any match of the variant would win)
        const auto searched = [&, first = first](const Size p)
        {
          return settings.peptide_min_length == 0
                 || anyPeptide(stretch, first, [&](const Size begin, const Size end) { return begin <= p - first && p - first < end; });
        };

        // the substitutions that can be nulls: (mass shift, position in the segment, residue), and those that add a
        // cleavage site
        std::vector<std::tuple<double, Size, char>> candidates;
        std::vector<std::pair<Size, char>> adding;
        for (Size offset = 0; offset < segment.residues.size(); ++offset)
        {
          const Size p = segment.start + offset;
          const char ref = protein[p];
          if (!isIndexableResidue(ref) || (p == 0 && ref == 'M')) { continue; }
          const bool same_sites_searched = searched(p);
          sitesAround(protein, p, ref, reference_sites);
          for (const char alt : std::string("ACDEFGHKLMNPQRSTVWY")) // (I has the mass of L)
          {
            const double shift = mass[alt] - mass[ref];
            const auto near = [](const double x, const double y) { return std::fabs(x - y) < SHIFT_TOLERANCE; };
            if (std::fabs(shift) < NEARLY_REFERENCE // (the residue itself, I and L, K and Q)
                || std::any_of(segment.annotated.begin(), segment.annotated.end(), [&](double x) { return near(shift, x); })
                || std::any_of(modified_by[ref].begin(), modified_by[ref].end(), [&](double x) { return near(shift, x); })
                || std::any_of(modified_by[alt].begin(), modified_by[alt].end(), [&](double x) { return near(shift, -x); }))
            {
              continue;
            }
            sitesAround(protein, p, alt, mutated_sites);
            if (mutated_sites == reference_sites)
            {
              if (same_sites_searched) { candidates.emplace_back(shift, offset, alt); }
            }
            else if (mutated_sites.size() > reference_sites.size())
            {
              stretch[p - first] = alt;
              if (searched(p)) { adding.emplace_back(offset, alt); }
              stretch[p - first] = ref;
            }
          }
        }
        // one null per mass shift
        std::sort(candidates.begin(), candidates.end());
        std::vector<std::vector<std::pair<Size, char>>> nulls;
        for (Size k = 0; k < candidates.size(); ++k)
        {
          const auto& [shift, offset, alt] = candidates[k];
          if (k == 0 || shift - std::get<0>(candidates[k - 1]) >= SHIFT_TOLERANCE) { nulls.emplace_back(); }
          nulls.back().emplace_back(offset, alt);
        }
        for (auto& null : nulls) { std::sort(null.begin(), null.end()); } // (not by the last digits of equal mass shifts)

        // A variant that adds a cleavage site cuts the segment: its peptides are shorter than those of the nulls above, and
        // chance matches of short peptides are more frequent and score higher (ions per square root of the length). Its nulls
        // add a site as well, each at another position or with another residue. Short segments have too few of these, and
        // peptides of nearly the same length: there the nulls above serve.
        const auto variantsOf = [&](const Size locus) // (the same variant of several proteins counts once)
        {
          std::set<Size> positions;
          for (const Size k : loci_[locus].variants) { positions.insert(status_[k].segment_position); }
          return positions.size();
        };
        Size needed_adding = 0;
        for (const Size locus : segment.loci) { needed_adding += surroundings[locus].adds_site ? settings.nulls * variantsOf(locus) : 0; }
        if (adding.size() < needed_adding && segment.residues.size() <= SHORT_SEGMENT) { needed_adding = 0; }
        const auto drawsAdding = [&](const Size locus) { return needed_adding > 0 && surroundings[locus].adds_site; };
        const bool enough_adding = adding.size() >= needed_adding;
        const bool enough = nulls.size() >= settings.nulls * static_cast<Size>(std::count_if(segment.loci.begin(), segment.loci.end(),
                                                                                             [&](const Size locus) { return !drawsAdding(locus); }));
        shuffler.portable_random_shuffle(nulls.begin(), nulls.end());
        for (auto& null : nulls) { shuffler.portable_random_shuffle(null.begin(), null.end()); }
        shuffler.portable_random_shuffle(adding.begin(), adding.end());
        for (const Size locus : segment.loci)
        {
          const bool draws_adding = drawsAdding(locus);
          if (!(draws_adding ? enough_adding : enough))
          {
            ++untested;
            continue;
          }
          // Those nearest to the variants (at the same distance: at random). The position matters: a variant at the first
          // residues of a peptide leaves nearly all y ions of the reference peptide as they are, one in the middle half of them.
          const auto distance = [&](const std::pair<Size, char>& substitution)
          {
            Size smallest = segment.residues.size();
            for (const Size k : loci_[locus].variants)
            {
              const auto [low, high] = std::minmax(status_[k].segment_position, substitution.first);
              smallest = std::min(smallest, high - low);
            }
            return smallest;
          };
          const auto nearer = [&](const auto& x, const auto& y) { return distance(x) < distance(y); };
          std::stable_sort(adding.rbegin(), adding.rend(), nearer); // (drawn from the end)
          for (auto& null : nulls) { std::stable_sort(null.begin(), null.end(), nearer); }
          std::stable_sort(nulls.begin(), nulls.end(), [&](const auto& x, const auto& y) { return nearer(x.front(), y.front()); });
          const Size variants = variantsOf(locus);
          std::vector<std::vector<std::pair<Size, char>>> drawn; // the substitutions of each null
          for (Size n = 0; n < settings.nulls; ++n)
          {
            if (draws_adding)
            {
              drawn.emplace_back(adding.end() - variants, adding.end());
              adding.resize(adding.size() - variants);
              continue;
            }
            // as many substitutions as the locus has variants, or the nearest number (of the mass shifts that are left)
            const auto null = std::max_element(nulls.begin(), nulls.end(), [&](const auto& x, const auto& y)
                                               { return std::min(x.size(), variants) < std::min(y.size(), variants); });
            drawn.emplace_back(null->begin(), null->begin() + std::min(null->size(), variants));
            nulls.erase(null);
          }
          // in every protein of the locus, as its variants
          std::vector<char> placed(settings.nulls, 0); // the nulls with a searched peptide in one of the proteins
          for (const auto& place : surroundings[locus].places)
          {
            const auto [entry, start] = place.second;
            const std::string& holder = db[entry].sequence;
            cleavageSites(segments, holder, sites);
            for (Size n = 0; n < drawn.size(); ++n)
            {
              for (const auto& [offset, alt] : drawn[n])
              {
                const Size p = start + offset;
                const std::string window = appendWindow(db[entry].identifier, holder, p, alt, false,
                  std::string(1, holder[p]) + StringUtils::toStr(p + 1) + std::string(1, alt), "_NULL_");
                if (window.empty()) { continue; } // (no searched peptide in this protein)
                placed[n] = 1;
                for (Window* w : {&windows_.at(window), &pending_decoys_.at(window)})
                {
                  w->null = true;
                  w->locus = static_cast<Int>(locus);
                }
              }
            }
          }
          if (std::count(placed.begin(), placed.end(), 1) == static_cast<std::ptrdiff_t>(settings.nulls)) { loci_[locus].nulls = settings.nulls; }
          else { ++untested; } // (the segment has peptides only in the protein it was looked up in)
        }
      }
    }
    // A peptide of a window that a protein has with I and L exchanged matches every spectrum as well as that of the protein. It is
    // not searched (excludedPeptides()), so that the hits are those of the protein. (With the same sequence, a hit has an evidence
    // of the protein. Not for a non-specific digestion.)
    if (!windows.empty() && settings.segment_decoys && settings.enzyme != EnzymaticDigestion::UnspecificCleavage)
    {
      const auto eachPeptide = [&](const std::string& sequence, const Size shift, const auto& use) // use(first, last)
      {
        anyPeptide(sequence, shift, [&](const Size first, const Size last)
        {
          if (in_range(last - first)) { use(first, last); }
          if (settings.clip_nterm_methionine && shift + first == 0 && sequence[0] == 'M' && last > 1 && in_range(last - 1))
          {
            use(Size(1), last);
          }
          return false;
        });
      };
      const auto part = [](const std::string& sequence, const Size first, const Size last)
      { return std::string_view(sequence).substr(first, last - first); };
      std::vector<std::tuple<std::size_t, UInt32, UInt32, UInt32>> of_windows; // (hash with L for I, window, first, last)
      std::unordered_map<std::string, Size> window_index;
      for (Size w = 0; w < windows.size(); ++w)
      {
        if (w < n_variant_windows) { window_index.emplace(windows[w].identifier, w); }
        const Window& window = windows_.at(windows[w].identifier);
        const std::string residues = withoutI(windows[w].sequence);
        eachPeptide(windows[w].sequence, window.shift, [&](const Size first, const Size last)
        {
          if (first >= window.region.second || window.region.first >= last) { return; }
          of_windows.emplace_back(std::hash<std::string_view>{}(part(residues, first, last)), static_cast<UInt32>(w),
                                  static_cast<UInt32>(first), static_cast<UInt32>(last));
        });
      }
      std::sort(of_windows.begin(), of_windows.end());
      std::set<std::string, std::less<>> of_proteins; // the peptides that a protein has with the same sequence
      for (const FASTAFile::FASTAEntry& entry : db)
      {
        const std::string residues = withoutI(entry.sequence);
        eachPeptide(entry.sequence, 0, [&](const Size first, const Size last)
        {
          const std::size_t hash = std::hash<std::string_view>{}(part(residues, first, last));
          for (auto it = std::lower_bound(of_windows.begin(), of_windows.end(), std::make_tuple(hash, UInt32(0), UInt32(0), UInt32(0)));
               it != of_windows.end() && std::get<0>(*it) == hash; ++it)
          {
            const auto [same_hash, w, begin, end] = *it;
            const std::string_view peptide = part(windows[w].sequence, begin, end);
            if (peptide == part(entry.sequence, first, last)) { of_proteins.emplace(peptide); }
            else if (withoutI(std::string(peptide)) == part(residues, first, last)) { excluded_peptides_->emplace(peptide); }
          }
        });
      }
      for (const std::string& peptide : of_proteins) { excluded_peptides_->erase(peptide); }
      // A locus is not tested if proteins have every peptide that could count for it (as for Locus::testable above)
      for (Locus& locus : loci_)
      {
        if (!locus.testable) { continue; }
        const bool only_at_end = std::fabs(locus.shift) < NEARLY_REFERENCE;
        bool own = false;
        for (const Size v : locus.variants)
        {
          const FASTAFile::FASTAEntry& entry = windows[window_index.at(status_[v].window)];
          const Window& window = windows_.at(entry.identifier);
          eachPeptide(entry.sequence, window.shift, [&](const Size first, const Size last)
          {
            const std::string_view peptide = part(entry.sequence, first, last);
            own = own || (first <= window.position && (only_at_end ? window.position + 1 == last : window.position < last)
                          && !of_proteins.contains(peptide) && !excluded_peptides_->contains(peptide));
          });
        }
        if (!own)
        {
          untested += locus.nulls > 0; // (otherwise counted above)
          locus.testable = false;
          locus.nulls = 0;
        }
      }
    }
    if (settings.nulls > 0)
    {
      OPENMS_LOG_INFO << "[ProSE] database:peff_nulls: " << loci_.size() - untested << " mass shifts of peptides with sequence "
                      << "variants are tested against " << settings.nulls << " other substitutions each ("
                      << windows.size() - n_variant_windows << " windows)." << std::endl;
      if (untested > 0)
      {
        OPENMS_LOG_WARN << "[ProSE] database:peff_nulls: " << untested << " of " << loci_.size() << " mass shifts of peptides "
                        << "with sequence variants are not tested: their peptide has fewer than " << settings.nulls
                        << " other substitutions per mass shift ('too_few_nulls', -out_variant_status), or no searched peptide "
                        << "that could count for the variant ('not_testable'). Fewer nulls (database:peff_nulls) or fewer variants "
                        << "of the same peptide (database:peff_targets) help in the first case, unless the peptide without the "
                        << "variant is outside the length range of the search." << std::endl;
      }
    }
    if (!targets.missing().empty())
    {
      std::string names;
      for (const std::string& name : targets.missing()) { names += (names.empty() ? "" : ", ") + name; }
      OPENMS_LOG_WARN << "[ProSE] database:peff_targets: no variant annotated in the database for " << names << "." << std::endl;
    }
    if (skipped > 0)
    {
      OPENMS_LOG_WARN << "[ProSE] database:peff_variants: " << skipped << " \\VariantSimple annotations were not searched (a "
                      << "position outside the protein, the residue it replaces, a stop codon at the first residue, a "
                      << "letter without a residue of known mass, or no peptide that a spectrum tells from the reference; see "
                      << "the variant status, -out_variant_status)." << std::endl;
    }
    if (complex_skipped > 0)
    {
      OPENMS_LOG_WARN << "[ProSE] database:peff_variants: " << complex_skipped << " \\VariantComplex annotations (insertions, "
                      << "deletions) were not searched: not supported." << std::endl;
    }
    db.insert(db.end(), std::make_move_iterator(windows.begin()), std::make_move_iterator(windows.end()));
    return n_variant_windows;
  }

  void ProSEPEFF::addDecoys(const std::vector<FASTAFile::FASTAEntry>& db, const std::string& decoy_prefix)
  {
    if (pending_decoys_.empty() || decoy_prefix.empty()) { return; }
    decoy_prefix_ = decoy_prefix;
    for (const FASTAFile::FASTAEntry& entry : db)
    {
      if (!StringUtils::hasPrefix(entry.identifier, decoy_prefix)) { continue; }
      const auto it = pending_decoys_.find(entry.identifier.substr(decoy_prefix.size()));
      if (it == pending_decoys_.end()) { continue; }
      Window decoy = it->second;
      decoy.parent = decoy_prefix + decoy.parent;
      (*regions_)[entry.identifier] = decoy.region;
      windows_[entry.identifier] = std::move(decoy);
    }
  }

  Size ProSEPEFF::size(const bool decoys) const
  {
    return static_cast<Size>(std::count_if(windows_.begin(), windows_.end(), [decoys](const auto& window) { return window.second.decoy == decoys; }));
  }

  const ProSEPEFF::Window* ProSEPEFF::find(const std::string& identifier) const
  {
    const auto it = windows_.find(identifier);
    return it == windows_.end() ? nullptr : &it->second;
  }

  void ProSEPEFF::mapToParents(std::vector<ProteinIdentification>& protein_ids, PeptideIdentificationList& peptide_ids) const
  {
    // whether @p sequence, at window position @p start of @p window, has an excluded modification at an excluded position
    const auto carriesExcludedModification = [this](const std::string& window, const Size start, const AASequence& sequence)
    {
      const auto it = exclusions_->find(window);
      if (it == exclusions_->end()) { return false; }
      for (const auto& [position, name] : it->second)
      {
        if (position < start || position - start >= sequence.size()) { continue; }
        const ResidueModification* mod = sequence[position - start].getModification();
        if (mod != nullptr && mod->getFullId() == name) { return true; }
      }
      return false;
    };
    // whether a mass shift alone, or with some of the variable modifications of a peptide, is less than @p limit: the peptide has
    // (nearly) the composition of the reference peptide with its other modifications
    const auto isReference = [this](const double shift, const AASequence& sequence, const double limit)
    {
      std::vector<double> sums{shift}; // with every subset of the modifications (a search allows a few)
      const auto add = [&](const ResidueModification* mod)
      {
        if (mod == nullptr || fixed_modifications_.count(mod->getFullId()) > 0) { return; }
        for (Size k = 0, n = sums.size(); k < n; ++k) { sums.push_back(sums[k] + mod->getDiffMonoMass()); }
      };
      add(sequence.getNTerminalModification());
      add(sequence.getCTerminalModification());
      for (Size k = 0; k < sequence.size(); ++k) { add(sequence[k].getModification()); }
      return std::any_of(sums.begin(), sums.end(), [limit](const double sum) { return std::fabs(sum) < limit; });
    };
    if (windows_.empty()) { return; }
    std::vector<PeptideEvidence> mapped, moved_evidences;
    std::set<std::string> variants;
    std::vector<std::pair<double, double>> best(scores_ ? loci_.size() : 0, {NO_MATCH, NO_MATCH}); // of this run, as Scores::best
    std::set<Int> variant_loci, null_loci; // of the evidences whose peptide holds the variant residue (targets)
    std::vector<Size> null_hits;           // the hits of an identification that only windows of nulls hold
    bool emptied = false;
    for (PeptideIdentification& id : peptide_ids)
    {
      null_hits.clear();
      for (Size rank = 0; rank < id.getHits().size(); ++rank)
      {
        PeptideHit& hit = id.getHits()[rank];
        const std::vector<PeptideEvidence>& evidences = hit.getPeptideEvidences();
        if (std::none_of(evidences.begin(), evidences.end(),
                         [this](const PeptideEvidence& e) { return windows_.count(e.getProteinAccession()) > 0; }))
        {
          continue;
        }
        mapped.clear();
        moved_evidences.clear();
        variants.clear();
        variant_loci.clear();
        null_loci.clear();
        bool null_window = false;
        bool other_entries = false; // an evidence of an entry that is no window
        for (const PeptideEvidence& evidence : evidences)
        {
          const Window* window = find(evidence.getProteinAccession());
          if (window == nullptr)
          {
            other_entries = true;
            mapped.push_back(evidence);
            continue;
          }
          const Int start = evidence.getStart(), end = evidence.getEnd();
          const bool positions = start >= 0 && end >= start;
          if (positions && (static_cast<Size>(start) >= window->region.second || static_cast<Size>(end) < window->region.first))
          {
            continue; // a peptide of the protein (or of its decoy) outside the residues the variant changes
          }
          if (positions && carriesExcludedModification(evidence.getProteinAccession(), static_cast<Size>(start), hit.getSequence()))
          {
            continue; // the reference peptide (the variant residue with a modification that makes it the reference)
          }
          // (no evidence for the variant if modifications make up for the mass shift, e.g. S -> A or Y -> F with an oxidized M: the
          // mass of the reference peptide, and most of its fragment ions; nor if nearly so, e.g. Q -> K, except for a peptide that
          // ends at the variant residue, i.e. was cut there)
          if (window->locus >= 0 && !window->decoy && positions && static_cast<Size>(start) <= window->position
              && window->position <= static_cast<Size>(end)
              && !isReference(window->mass_shift, hit.getSequence(),
                              window->position == static_cast<Size>(end) ? SHIFT_TOLERANCE : NEARLY_REFERENCE))
          {
            (window->null ? null_loci : variant_loci).insert(window->locus);
          }
          if (window->null)
          {
            null_window = true;
            continue;
          }
          PeptideEvidence moved = evidence;
          moved.setProteinAccession(window->parent);
          if (positions)
          {
            moved.setStart(static_cast<Int>(start + window->shift));
            moved.setEnd(static_cast<Int>(end + window->shift));
          }
          moved_evidences.push_back(std::move(moved));
          variants.insert(window->parent + ":" + window->variant); // (a decoy: its decoy protein, e.g. "DECOY_sp:P01:G10A")
        }
        // the score of the loci: the best hit of the spectrum, with a peptide that only variants (only nulls) hold
        const bool of_variant = !other_entries && !variants.empty();
        const bool of_null = null_window && mapped.empty() && moved_evidences.empty();
        if (rank == 0 && !best.empty() && (of_variant || of_null))
        {
          const double score = locusScore(id, hit);
          for (const Int k : of_null ? null_loci : variant_loci)
          {
            double& locus_score = of_null ? best[k].second : best[k].first;
            locus_score = std::max(locus_score, score);
          }
        }
        if (of_null)
        {
          null_hits.push_back(rank);
          continue;
        }
        // The evidences moved to a protein, once per protein position: one at the position of an evidence of the protein
        // itself is that one (e.g. the peptide that ends the truncated protein of a stop codon, which the protein has with
        // the residue after it); the residues before and after the peptide are those of the protein then.
        const auto same_position = [](const PeptideEvidence& a, const PeptideEvidence& b)
        {
          return a.getProteinAccession() == b.getProteinAccession() && a.getStart() == b.getStart() && a.getEnd() == b.getEnd();
        };
        for (PeptideEvidence& moved : moved_evidences)
        {
          if (std::none_of(mapped.begin(), mapped.end(), [&](const PeptideEvidence& e) { return same_position(e, moved); }))
          {
            mapped.push_back(std::move(moved));
          }
        }
        moved_evidences.clear();
        if (mapped.empty()) { continue; } // (not expected: the hit came from a peptide in a region; keep it as it is)
        std::sort(mapped.begin(), mapped.end());
        mapped.erase(std::unique(mapped.begin(), mapped.end()), mapped.end());
        std::set<std::string> accessions;
        for (const PeptideEvidence& evidence : mapped) { accessions.insert(evidence.getProteinAccession()); }
        hit.setPeptideEvidences(mapped);
        if (hit.metaValueExists("protein_references"))
        {
          hit.setMetaValue("protein_references", accessions.size() == 1 ? "unique" : "non-unique");
        }
        if (hit.metaValueExists("target_decoy")) // (without the windows of nulls)
        {
          const Size decoys = decoy_prefix_.empty() ? 0 : static_cast<Size>(std::count_if(accessions.begin(), accessions.end(),
            [this](const std::string& accession) { return StringUtils::hasPrefix(accession, decoy_prefix_); }));
          hit.setTargetDecoyType(decoys == 0 ? PeptideHit::TargetDecoyType::TARGET
                                 : decoys == accessions.size() ? PeptideHit::TargetDecoyType::DECOY : PeptideHit::TargetDecoyType::TARGET_DECOY);
        }
        if (of_variant)
        {
          std::string joined;
          for (const std::string& variant : variants) { joined += (joined.empty() ? "" : ",") + variant; }
          hit.setMetaValue(variantMetaValue(), joined);
        }
      }
      if (null_hits.empty()) { continue; }
      std::vector<PeptideHit>& hits = id.getHits();
      for (auto k = null_hits.rbegin(); k != null_hits.rend(); ++k) { hits.erase(hits.begin() + static_cast<SignedSize>(*k)); }
      for (Size rank = 0; rank < hits.size(); ++rank) { hits[rank].setRank(static_cast<UInt>(rank)); }
      emptied = emptied || hits.empty();
    }
    if (emptied)
    {
      peptide_ids.erase(std::remove_if(peptide_ids.begin(), peptide_ids.end(), [](const PeptideIdentification& id)
                                       { return id.getHits().empty(); }), peptide_ids.end());
    }
    if (scores_)
    {
      const std::lock_guard<std::mutex> lock(scores_->mutex);
      for (Size k = 0; k < best.size(); ++k)
      {
        scores_->best[k].first = std::max(scores_->best[k].first, best[k].first);
        scores_->best[k].second = std::max(scores_->best[k].second, best[k].second);
      }
    }

    for (ProteinIdentification& protein_id : protein_ids)
    {
      std::vector<ProteinHit>& hits = protein_id.getHits();
      std::unordered_set<std::string> present;
      for (const ProteinHit& hit : hits)
      {
        if (windows_.count(hit.getAccession()) == 0) { present.insert(hit.getAccession()); }
      }
      std::vector<ProteinHit> kept;
      kept.reserve(hits.size());
      std::vector<ProteinHit> added;
      for (ProteinHit& hit : hits)
      {
        const Window* window = find(hit.getAccession());
        if (window == nullptr)
        {
          kept.push_back(std::move(hit));
          continue;
        }
        if (!window->null && present.insert(window->parent).second)
        {
          // the protein of the window had no hit: one like the window's (target_decoy etc.), without its residues
          ProteinHit parent = std::move(hit);
          parent.setAccession(window->parent);
          parent.setSequence("");
          parent.setDescription("");
          added.push_back(std::move(parent));
        }
      }
      kept.insert(kept.end(), std::make_move_iterator(added.begin()), std::make_move_iterator(added.end()));
      hits = std::move(kept);
    }
  }

  // static
  std::vector<double> ProSEPEFF::competitionQValues(const std::vector<std::pair<double, double>>& scores, const Size nulls)
  {
    std::vector<double> q_values(scores.size(), -1.0);
    std::vector<Size> order;
    for (Size k = 0; k < scores.size(); ++k)
    {
      if (std::max(scores[k].first, scores[k].second) > NO_MATCH) { order.push_back(k); }
    }
    const auto wins = [&](const Size k) { return scores[k].first > scores[k].second; };
    std::sort(order.begin(), order.end(), [&](const Size a, const Size b)
    {
      const double x = std::max(scores[a].first, scores[a].second), y = std::max(scores[b].first, scores[b].second);
      return x != y ? x > y : wins(a) < wins(b);
    });
    Size winning = 0, losing = 0;
    for (const Size k : order)
    {
      (wins(k) ? winning : losing) += 1;
      q_values[k] = winning == 0 ? 1.0 : std::min(1.0, static_cast<double>(1 + losing) / static_cast<double>(nulls * winning));
    }
    double smallest = 1.0;
    for (auto k = order.rbegin(); k != order.rend(); ++k)
    {
      smallest = std::min(smallest, q_values[*k]);
      q_values[*k] = wins(*k) ? smallest : 1.0;
    }
    return q_values;
  }

  std::vector<double> ProSEPEFF::getLocusQValues() const
  {
    std::vector<double> q_values(loci_.size(), -1.0);
    if (!scores_) { return q_values; }
    std::vector<Size> tested;
    std::vector<std::pair<double, double>> scores;
    {
      const std::lock_guard<std::mutex> lock(scores_->mutex);
      for (Size k = 0; k < loci_.size(); ++k)
      {
        if (loci_[k].nulls == 0) { continue; }
        tested.push_back(k);
        scores.push_back(scores_->best[k]);
      }
    }
    const std::vector<double> q_tested = competitionQValues(scores, nulls_);
    for (Size k = 0; k < tested.size(); ++k) { q_values[tested[k]] = q_tested[k]; }
    return q_values;
  }

  namespace
  {
    // The bonds of the peptide of @p hit with a matched fragment ion (hit.getPeakAnnotations()): [i] between residues i - 1 and i
    std::vector<char> matchedBonds(const PeptideHit& hit)
    {
      const Size length = hit.getSequence().size();
      std::vector<char> bonds(length + 1, 0);
      for (const PeptideHit::PeakAnnotation& peak : hit.getPeakAnnotations())
      {
        // the number of residues of the ion: "b5+", "y3-H2O1+", "z.4+" -> 5, 3, 4
        const std::string& name = peak.annotation;
        const bool prefix = !name.empty() && name[0] >= 'a' && name[0] <= 'c';
        const bool suffix = !name.empty() && name[0] >= 'x' && name[0] <= 'z';
        if (!prefix && !suffix) { continue; }
        const Size first = name.find_first_not_of(".'", 1);
        Size number = 0;
        for (Size k = first; k < name.size() && name[k] >= '0' && name[k] <= '9'; ++k) { number = 10 * number + static_cast<Size>(name[k] - '0'); }
        if (number > 0 && number < length) { bonds[prefix ? number : length - number] = 1; }
      }
      return bonds;
    }
  }

  std::vector<ProSEPEFF::VariantCounts> ProSEPEFF::countPSMs(const std::vector<const PeptideIdentificationList*>& runs,
                                                            const double q_threshold) const
  {
    std::vector<VariantCounts> counts(status_.size());
    // the searched variants by their name in variantMetaValue() ("protein:variant"); the variants of each protein with
    // their 0-based positions (for the reference PSMs)
    std::unordered_map<std::string, Size> by_name;
    std::unordered_map<std::string, std::vector<std::pair<Size, Size>>> by_protein;
    for (Size k = 0; k < status_.size(); ++k)
    {
      const VariantStatus& status = status_[k];
      if (status.searched) { by_name.emplace(status.protein + ":" + status.variant, k); }
      if (status.position > 0) { by_protein[status.protein].emplace_back(status.position - 1, k); }
    }
    std::vector<char> in_run(status_.size());
    std::set<std::pair<Size, Size>> separated; // variants with one of their locus that a PSM tells apart
    std::set<Size> covered;
    std::vector<std::string> names;
    for (const PeptideIdentificationList* run : runs)
    {
      if (run == nullptr) { continue; }
      std::fill(in_run.begin(), in_run.end(), 0);
      for (const PeptideIdentification& id : *run)
      {
        if (id.getHits().empty()) { continue; }
        const PeptideHit& hit = id.getHits()[0];
        if (hit.isDecoy()) { continue; }
        const bool q_values = id.getScoreType().find("q-value") != std::string::npos;
        const double q = hit.getScore();
        const bool passing = !q_values || q <= q_threshold;
        if (hit.metaValueExists(variantMetaValue()))
        {
          StringUtils::split(hit.getMetaValue(variantMetaValue()).toString(), ',', names);
          for (const std::string& name : names)
          {
            const auto it = by_name.find(name);
            if (it == by_name.end()) { continue; }
            VariantCounts& c = counts[it->second];
            ++c.psms;
            if (q_values && (c.best_q < 0.0 || q < c.best_q)) { c.best_q = q; }
            if (passing)
            {
              ++c.passing_psms;
              in_run[it->second] = 1;
              const VariantStatus& status = status_[it->second];
              for (const PeptideEvidence& evidence : hit.getPeptideEvidences())
              {
                const Int position = static_cast<Int>(status.position) - 1 - evidence.getStart(); // of the variant residue
                const Int length = static_cast<Int>(hit.getSequence().size());
                if (evidence.getProteinAccession() != status.protein || evidence.getStart() < 0 || position < 0 || position >= length
                    || status.kind != VariantKind::SIMPLE)
                {
                  continue;
                }
                if (hit.getPeakAnnotations().empty()) { break; }
                c.annotated = true;
                const std::vector<char> bonds = matchedBonds(hit);
                c.flanking_ions = std::max<Size>(c.flanking_ions, static_cast<Size>(bonds[position]) + static_cast<Size>(bonds[position + 1]));
                if (status.locus < 0) { break; }
                for (const Size other : loci_[status.locus].variants)
                {
                  const Int there = position + static_cast<Int>(status_[other].segment_position) - static_cast<Int>(status.segment_position);
                  if (there < 0 || there >= length
                      || std::any_of(bonds.begin() + std::min(position, there) + 1, bonds.begin() + std::max(position, there) + 1,
                                     [](const char bond) { return bond != 0; }))
                  {
                    separated.emplace(it->second, other);
                  }
                }
                break;
              }
            }
          }
          continue;
        }
        if (!passing) { continue; }
        covered.clear();
        const std::string residues = hit.getSequence().toUnmodifiedString();
        for (const PeptideEvidence& evidence : hit.getPeptideEvidences())
        {
          const auto it = by_protein.find(evidence.getProteinAccession());
          if (it == by_protein.end() || evidence.getStart() < 0 || evidence.getEnd() < evidence.getStart()) { continue; }
          const Size start = static_cast<Size>(evidence.getStart());
          for (const auto& [position, k] : it->second)
          {
            if (position < start || position > static_cast<Size>(evidence.getEnd())) { continue; }
            // the reference residue at the position (not a variant peptide that another entry holds as well)
            const char reference = status_[k].reference;
            if (reference != '\0' && (position - start >= residues.size() || residues[position - start] != reference)) { continue; }
            covered.insert(k);
          }
        }
        for (Size k : covered) { ++counts[k].reference_passing_psms; }
      }
      for (Size k = 0; k < status_.size(); ++k) { counts[k].passing_runs += in_run[k]; }
    }
    for (Size k = 0; k < status_.size(); ++k)
    {
      if (!counts[k].annotated || status_[k].locus < 0) { continue; }
      for (const Size other : loci_[status_[k].locus].variants)
      {
        const bool same_variant = status_[other].segment_position == status_[k].segment_position
                                  && status_[other].variant.back() == status_[k].variant.back(); // (of another protein)
        if (!same_variant && separated.count({k, other}) == 0)
        {
          counts[k].not_separated.push_back(other);
        }
      }
    }
    return counts;
  }

  void ProSEPEFF::storeVariantStatus(const std::string& filename, const std::vector<const PeptideIdentificationList*>& runs,
                                     const double q_threshold) const
  {
    std::ofstream out(filename);
    if (!out)
    {
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }
    const std::vector<VariantCounts> counts = countPSMs(runs, q_threshold);
    const std::vector<double> locus_q = getLocusQValues();
    std::map<std::pair<char, std::string>, std::string> similar; // modifications by reference residue and mass shift
    out << "protein\tposition\tvariant\tkind\tstatus\treason\twindow\tpsms\tpsms_q\truns_q\tbest_q\treference_psms_q\t"
        << "locus\tvariant_fdr\tvariant_q\tflanking_ions\tnot_separated_from\tsimilar_modifications\n";
    for (Size k = 0; k < status_.size(); ++k)
    {
      const VariantStatus& s = status_[k];
      const VariantCounts& c = counts[k];
      out << s.protein << '\t' << s.position << '\t' << s.variant << '\t' << kindName(s.kind) << '\t'
          << (s.searched ? "searched" : "not_searched") << '\t' << s.reason << '\t' << s.window << '\t'
          << c.psms << '\t' << c.passing_psms << '\t' << c.passing_runs << '\t';
      if (c.best_q >= 0.0) { out << c.best_q; } // (stream formatting: 0.001, not 1.0e-03)
      out << '\t' << c.reference_passing_psms << '\t';
      std::string shift;
      if (s.searched && s.kind == VariantKind::SIMPLE)
      {
        std::ostringstream formatted;
        formatted.setf(std::ios::fixed | std::ios::showpos);
        formatted.precision(4);
        formatted << s.shift;
        shift = formatted.str();
      }
      if (s.locus >= 0) { out << loci_[s.locus].segment << shift; }
      out << '\t';
      if (s.searched)
      {
        out << (nulls_ == 0 ? "off" : s.kind == VariantKind::STOP_GAIN ? "stop_gain"
                : loci_[s.locus].nulls > 0 ? "tested" : loci_[s.locus].testable ? "too_few_nulls" : "not_testable");
      }
      out << '\t';
      if (s.locus >= 0 && locus_q[s.locus] >= 0.0) { out << locus_q[s.locus]; }
      out << '\t';
      if (c.annotated) { out << c.flanking_ions; }
      out << '\t';
      for (Size n = 0; n < c.not_separated.size(); ++n) { out << (n == 0 ? "" : ",") << status_[c.not_separated[n]].variant; }
      out << '\t';
      if (!shift.empty())
      {
        const auto [names, added] = similar.emplace(std::make_pair(s.reference, shift), std::string());
        if (added)
        {
          std::vector<const ResidueModification*> modifications;
          ModificationsDB::getInstance()->searchModificationsByDiffMonoMass(modifications, s.modification_shift, SHIFT_TOLERANCE,
            std::string(1, s.reference), ResidueModification::ANYWHERE);
          std::set<std::string> sorted;
          for (const ResidueModification* mod : modifications)
          {
            // (UniMod lists the substitutions themselves as modifications, too)
            if (mod->getSourceClassification() != ResidueModification::AA_SUBSTITUTION) { sorted.insert(mod->getFullId()); }
          }
          for (const std::string& name : sorted) { names->second += (names->second.empty() ? "" : ",") + name; }
        }
        out << names->second;
        // the reference peptide without NH3 at its N-terminus, one 13C peak on (L -> P)
        const char first = s.locus >= 0 ? loci_[s.locus].segment.front() : '\0';
        if ((first == 'Q' || first == 'C') && std::fabs(s.shift + 17.026549 - Constants::C13C12_MASSDIFF_U) < SHIFT_TOLERANCE)
        {
          out << (names->second.empty() ? "" : ",") << (first == 'Q' ? "Gln->pyro-Glu (N-term Q)" : "Ammonia-loss (N-term C)");
        }
      }
      out << '\n';
    }
    out.close(); // (a failed write of the last block shows here)
    if (out.fail())
    {
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }
  }
}
