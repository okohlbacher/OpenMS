// Copyright (c) 2002-present, The OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer:  $
// $Authors:  $
// --------------------------------------------------------------------------

// ProSEPEFF: which variants are searched, and the q-values of the variants (null substitutions, database:peff_nulls).
// The windows of the variants themselves are tested in ProSEPEFF_test.

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/ANALYSIS/ID/PROSE/ProSEPEFF.h>
///////////////////////////

#include <OpenMS/ANALYSIS/ID/PROSE/ProSEAlgorithm.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/ProteaseDigestion.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CHEMISTRY/TheoreticalSpectrumGenerator.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/KERNEL/MSExperiment.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <tuple>

using namespace OpenMS;
using namespace std;

namespace
{
  // 100 residues; tryptic segments (1-based): MSDER 1-5, EK 6-7, VLGFHQR 8-14, MPNASTICYWDLK 15-27, EGFVR 28-32,
  // THQPSANLDIK 33-43, CMYK 44-47, WTER 48-51, HASGDFLKPIVEQNCTMYR 52-70, GWSADELK 71-78, HPFNQGTICMSYR 79-91,
  // EWDAVLKPH 92-100
  const string P01 = "MSDEREKVLGFHQRMPNASTICYWDLKEGFVRTHQPSANLDIKCMYKWTERHASGDFLKPIVEQNCTMYRGWSADELKHPFNQGTICMSYREWDAVLKPH";
  const double INF = numeric_limits<double>::infinity();

  // the settings of a tryptic search: 7 to 40 residues, one missed cleavage
  ProSEPEFF::Settings settings(Size nulls = 0)
  {
    ProSEPEFF::Settings s;
    s.peptide_max_length = 40;
    s.peptide_min_length = 7;
    s.missed_cleavages = 1;
    s.nulls = nulls;
    return s;
  }

  FASTAFile::FASTAEntry entry(const string& identifier, const string& variants, const string& sequence)
  {
    return {identifier, variants.empty() ? "" : "\\VariantSimple=" + variants, sequence};
  }

  // the reason of every recorded variant ("": searched)
  map<string, string> reasons(vector<FASTAFile::FASTAEntry> db, const ProSEPEFF::Settings& s)
  {
    ProSEPEFF peff;
    peff.addVariantWindows(db, s);
    map<string, string> out;
    for (const ProSEPEFF::VariantStatus& status : peff.getVariantStatus())
    {
      out[status.variant] = status.reason;
      if (status.searched != status.reason.empty()) { out[status.variant] = "inconsistent"; }
    }
    return out;
  }

  double residueMass(char c)
  {
    return ResidueDB::getInstance()->getResidue(static_cast<unsigned char>(c))->getMonoWeight(Residue::Internal);
  }

  vector<pair<Size, Size>> segmentsOf(const string& sequence)
  {
    ProteaseDigestion d;
    d.setEnzyme("Trypsin");
    d.setMissedCleavages(0);
    vector<pair<Size, Size>> spans;
    d.digestUnmodified(sequence, spans, 1, 0);
    return spans;
  }

  // a null window of a database: its protein position (0-based), residues and mass shift
  struct Null
  {
    string parent;
    Size position;
    char reference, residue;
    double shift;
    Int locus;
  };

  vector<Null> nullsOf(const ProSEPEFF& peff, const vector<FASTAFile::FASTAEntry>& db)
  {
    map<string, string> proteins;
    for (const FASTAFile::FASTAEntry& e : db) { proteins[e.identifier] = e.sequence; }
    vector<Null> out;
    for (const FASTAFile::FASTAEntry& e : db)
    {
      const ProSEPEFF::Window* w = peff.find(e.identifier);
      if (w == nullptr || !w->null) { continue; }
      const Size position = w->position + w->shift;
      const char reference = proteins[w->parent][position], residue = e.sequence[w->position];
      out.push_back({w->parent, position, reference, residue, residueMass(residue) - residueMass(reference), w->locus});
    }
    return out;
  }

  // the number of mass shifts that are 0.02 Da apart
  Size massShifts(vector<double> values)
  {
    sort(values.begin(), values.end());
    Size different = values.empty() ? 0 : 1;
    for (Size k = 1; k < values.size(); ++k) { different += values[k] - values[k - 1] >= 0.02; }
    return different;
  }

  string sequenceOf(const vector<FASTAFile::FASTAEntry>& db, const string& identifier)
  {
    for (const FASTAFile::FASTAEntry& e : db) { if (e.identifier == identifier) { return e.sequence; } }
    return "";
  }

  // a hit of a window (or protein) with a score
  PeptideHit hit(const string& sequence, double score, const vector<PeptideEvidence>& evidences)
  {
    PeptideHit h(score, 0, 2, AASequence::fromString(sequence));
    h.setPeptideEvidences(evidences);
    return h;
  }

  PeptideIdentification spectrum(vector<PeptideHit> hits)
  {
    PeptideIdentification id;
    id.setScoreType("ln(hyperscore)");
    id.setHigherScoreBetter(true);
    for (Size rank = 0; rank < hits.size(); ++rank) { hits[rank].setRank(static_cast<UInt>(rank)); }
    id.setHits(hits);
    return id;
  }

  // the evidence of a peptide at protein position @p begin (0-based) on a window
  PeptideEvidence on(const ProSEPEFF& peff, const string& window, Size begin, Size length)
  {
    const Int start = static_cast<Int>(begin) - static_cast<Int>(peff.find(window)->shift);
    return PeptideEvidence(window, start, start + static_cast<Int>(length) - 1, 'R', 'H');
  }

  PeptideHit withIons(PeptideHit h, const vector<string>& ions)
  {
    vector<PeptideHit::PeakAnnotation> peaks(ions.size());
    for (Size k = 0; k < ions.size(); ++k)
    {
      peaks[k].annotation = ions[k];
      peaks[k].charge = 1;
      peaks[k].mz = 100.0;
      peaks[k].intensity = 1.0;
    }
    h.setPeakAnnotations(peaks);
    return h;
  }

  // the q-value of the first locus after a run with the given identifications
  double qValue(vector<FASTAFile::FASTAEntry> db, const ProSEPEFF::Settings& s,
                const function<PeptideIdentificationList(const ProSEPEFF&, const vector<FASTAFile::FASTAEntry>&)>& identify)
  {
    ProSEPEFF peff;
    peff.addVariantWindows(db, s);
    PeptideIdentificationList ids = identify(peff, db);
    vector<ProteinIdentification> none;
    peff.mapToParents(none, ids);
    return peff.getLocusQValues()[0];
  }

  // ... with one hit of a variant of protein P: @p peptide at protein position @p begin (0-based)
  double qValue(const string& variant, const ProSEPEFF::Settings& s, const string& peptide, Size begin)
  {
    const string annotation = "(" + variant.substr(1, variant.size() - 2) + "|" + variant.back() + ")";
    return qValue({entry("P", annotation, P01)}, s, [&](const ProSEPEFF& peff, const vector<FASTAFile::FASTAEntry>&)
    {
      PeptideIdentificationList ids;
      ids.push_back(spectrum({hit(peptide, 9.0, {on(peff, "P_VAR_" + variant, begin, AASequence::fromString(peptide).size())})}));
      return ids;
    });
  }

  // countPSMs() of one run with these hits: (window, peptide, protein position (0-based), ions)
  vector<ProSEPEFF::VariantCounts> countsOf(vector<FASTAFile::FASTAEntry> db, const ProSEPEFF::Settings& s,
                                            const vector<tuple<string, string, Size, vector<string>>>& hits)
  {
    ProSEPEFF peff;
    peff.addVariantWindows(db, s);
    PeptideIdentificationList ids;
    for (const auto& [window, peptide, begin, ions] : hits)
    {
      ids.push_back(spectrum({withIons(hit(peptide, 8.0, {on(peff, window, begin, peptide.size())}), ions)}));
    }
    vector<ProteinIdentification> none;
    peff.mapToParents(none, ids);
    return peff.countPSMs({&ids}, 0.01);
  }

  // storeVariantStatus() without PSMs: variant -> column -> value
  map<string, map<string, string>> tableOf(vector<FASTAFile::FASTAEntry> db, const ProSEPEFF::Settings& s, const string& filename)
  {
    ProSEPEFF peff;
    peff.addVariantWindows(db, s);
    peff.storeVariantStatus(filename, {}, 0.01);
    map<string, map<string, string>> rows;
    ifstream in(filename);
    string line;
    vector<string> header, values;
    getline(in, line);
    StringUtils::split(line, '\t', header);
    while (getline(in, line))
    {
      StringUtils::split(line, '\t', values);
      for (Size k = 0; k < min(values.size(), header.size()); ++k) { rows[values[2]][header[k]] = values[k]; }
    }
    return rows;
  }
}

namespace
{
  // Complete searches: 30 proteins of random residues, variants of some of their peptides, theoretical spectra
  struct Data
  {
    vector<FASTAFile::FASTAEntry> proteins;    // without annotation
    vector<FASTAFile::FASTAEntry> annotated;   // the same with variants
    set<string> present, absent;               // "protein:variant"
    PeakMap spectra;
    set<string> reference_peptides;            // those with a spectrum
  };

  MSSpectrum makeSpectrum(const AASequence& peptide, Size index, double shift = 0.0, Size shifted_from = 0)
  {
    static const TheoreticalSpectrumGenerator generator = []()
    {
      TheoreticalSpectrumGenerator g;
      Param p = g.getParameters();
      p.setValue("add_first_prefix_ion", "true");
      g.setParameters(p);
      return g;
    }();
    MSSpectrum s;
    if (shift == 0.0) { generator.getSpectrum(s, peptide, 1, 1); }
    else
    {
      // a modification that is not searched, at residue shifted_from; ions of every second bond
      for (Size n = 1; n < peptide.size(); n += 2)
      {
        for (const double mz : {peptide.getPrefix(n).getMonoWeight(Residue::BIon, 1) + (n > shifted_from ? shift : 0.0),
                                peptide.getSuffix(n).getMonoWeight(Residue::YIon, 1) + (n >= peptide.size() - shifted_from ? shift : 0.0)})
        {
          Peak1D peak;
          peak.setMZ(mz);
          peak.setIntensity(1.0f);
          s.push_back(peak);
        }
      }
    }
    s.sortByPosition();
    s.setMSLevel(2);
    s.setRT(100.0 + static_cast<double>(index));
    s.setNativeID("spectrum=" + StringUtils::toStr(index));
    Precursor precursor;
    precursor.setMZ(peptide.getMZ(2) + shift / 2.0);
    precursor.setCharge(2);
    s.setPrecursors({precursor});
    return s;
  }

  const Data& data()
  {
    static const Data d = []()
    {
      Data x;
      mt19937 rng(11);
      const auto draw = [&rng](Size n) { return static_cast<Size>(rng() % n); };
      const string others = "ADEFGHILMNPQSTVWY";
      for (Size i = 0; i < 30; ++i)
      {
        string sequence = "M";
        while (sequence.size() < 300) { sequence += draw(9) == 0 ? string("KR")[draw(2)] : others[draw(others.size())]; }
        const string name = "sp|P" + StringUtils::toStr(10000 + i) + "|TEST" + StringUtils::toStr(i);
        vector<pair<Size, Size>> segments = segmentsOf(sequence);
        segments.erase(remove_if(segments.begin(), segments.end(), [](const pair<Size, Size>& s)
                                 { return s.second < 9 || s.second > 22 || s.first == 0; }), segments.end());
        string annotation;
        for (Size k = 0; k < segments.size(); ++k)
        {
          const AASequence reference = AASequence::fromString(sequence.substr(segments[k].first, segments[k].second));
          x.reference_peptides.insert(reference.toString());
          x.spectra.addSpectrum(makeSpectrum(reference, x.spectra.size()));
          if (k >= 2) { continue; }
          // a variant of the peptide, without a change of the cleavage sites, no I/L, no deamidation (endless for the P of
          // a KP or RP, which this seed does not draw)
          const Size offset = 2 + draw(segments[k].second - 4), position = segments[k].first + offset;
          string mutated = sequence;
          char residue = 0;
          do
          {
            residue = others[draw(others.size())];
            mutated[position] = residue;
          } while (fabs(residueMass(residue) - residueMass(sequence[position])) < 1.1 || segmentsOf(mutated) != segmentsOf(sequence));
          const string variant = string(1, sequence[position]) + StringUtils::toStr(position + 1) + residue;
          annotation += "(" + StringUtils::toStr(position + 1) + "|" + residue + ")";
          if (i < 8 && k == 0) // in the sample
          {
            x.present.insert(name + ":" + variant);
            x.spectra.addSpectrum(makeSpectrum(AASequence::fromString(mutated.substr(segments[k].first, segments[k].second)), x.spectra.size()));
          }
          else { x.absent.insert(name + ":" + variant); }
          // the reference peptide with the mass shift of a substitution (of this peptide) at some residue: what a variant search
          // takes for a variant
          for (Size n = 0; n < 3; ++n)
          {
            const char from = sequence[segments[k].first + draw(segments[k].second - 1)], to = others[draw(others.size())];
            const double shift = residueMass(to) - residueMass(from);
            if (fabs(shift) > 1.1) { x.spectra.addSpectrum(makeSpectrum(reference, x.spectra.size(), shift, draw(segments[k].second - 1))); }
          }
        }
        x.proteins.push_back({name, "", sequence});
        x.annotated.push_back({name, "\\VariantSimple=" + annotation, sequence});
      }
      x.spectra.updateRanges();
      return x;
    }();
    return d;
  }

  Param searchParameters(const Param& extra)
  {
    Param p = ProSEAlgorithm().getParameters();
    p.setValue("precursor:mass_tolerance_lower", 10.0);
    p.setValue("precursor:mass_tolerance_upper", 10.0);
    p.setValue("precursor:mass_tolerance_unit", "ppm");
    p.setValue("fragment:mass_tolerance", 20.0);
    p.setValue("fragment:mass_tolerance_unit", "ppm");
    p.setValue("modifications:fixed", vector<string>{});
    p.setValue("modifications:variable", vector<string>{});
    p.setValue("decoys", "generate");
    p.setValue("rescore", "false");
    p.setValue("FDR:PSM", 0.0);
    p.setValue("peptide:missed_cleavages", 1);
    p.update(extra, false);
    return p;
  }

  struct Result
  {
    ProSEAlgorithm::ExitCodes exit_code;
    vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    shared_ptr<const ProSEPEFF> peff;
  };

  Result search(const vector<FASTAFile::FASTAEntry>& db, const Param& extra)
  {
    ProSEAlgorithm algorithm;
    algorithm.setParameters(searchParameters(extra));
    Result r;
    PeakMap spectra = data().spectra;
    r.exit_code = algorithm.search(spectra, db, r.proteins, r.peptides);
    r.peff = algorithm.getVariantWindows();
    return r;
  }

  // the variants with a q-value of at most @p level
  set<string> candidates(const ProSEPEFF& peff, double level)
  {
    const vector<double> q = peff.getLocusQValues();
    set<string> names;
    for (const ProSEPEFF::VariantStatus& s : peff.getVariantStatus())
    {
      if (s.locus >= 0 && q[s.locus] >= 0.0 && q[s.locus] <= level) { names.insert(s.protein + ":" + s.variant); }
    }
    return names;
  }

  bool namesWindow(const Result& r)
  {
    for (const ProteinHit& protein : r.proteins[0].getHits())
    {
      if (protein.getAccession().find("_NULL_") != string::npos || protein.getAccession().find("_VAR_") != string::npos) { return true; }
    }
    for (const PeptideIdentification& id : r.peptides)
    {
      if (id.getHits().empty()) { return true; }
      for (const PeptideHit& h : id.getHits())
      {
        if (h.getPeptideEvidences().empty()) { return true; }
        for (const PeptideEvidence& e : h.getPeptideEvidences())
        {
          if (e.getProteinAccession().find("_NULL_") != string::npos || e.getProteinAccession().find("_VAR_") != string::npos) { return true; }
        }
      }
    }
    return false;
  }

  map<string, string> bestHits(const Result& r) // by spectrum
  {
    map<string, string> hits;
    for (const PeptideIdentification& id : r.peptides)
    {
      hits[id.getSpectrumReference()] = id.getHits()[0].getSequence().toString() + " " + StringUtils::toStr(id.getHits()[0].getScore());
    }
    return hits;
  }
}

START_TEST(ProSEPEFFVariantFDR, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

START_SECTION(([EXTRA] variants that no spectrum tells from the reference are not searched))
{
  // I and L exchanged; N -> D and Q -> E are deamidation, also if it is not searched; the reverse is searched
  map<string, string> r = reasons({entry("P", "(9|I)(21|L)(17|D)(13|E)(40|N)(17|S)", P01)}, settings());
  TEST_STRING_EQUAL(r["L9I"], "isobaric_to_reference")
  TEST_STRING_EQUAL(r["I21L"], "isobaric_to_reference")
  TEST_STRING_EQUAL(r["N17D"], "equivalent_to_modified_reference")
  TEST_STRING_EQUAL(r["Q13E"], "equivalent_to_modified_reference")
  TEST_STRING_EQUAL(r["L40N"], "")
  TEST_STRING_EQUAL(r["N17S"], "")
  // other modifications that give the variant residue only if they are searched: D + methyl = E, S + acetyl = E
  const vector<FASTAFile::FASTAEntry> db = {entry("P", "(25|E)(73|E)", P01)};
  r = reasons(db, settings());
  TEST_STRING_EQUAL(r["D25E"], "")
  TEST_STRING_EQUAL(r["S73E"], "")
  ProSEPEFF::Settings s = settings();
  s.variable_modifications = {"Methyl (D)", "Acetyl (S)"};
  r = reasons(db, s);
  TEST_STRING_EQUAL(r["D25E"], "equivalent_to_modified_reference")
  TEST_STRING_EQUAL(r["S73E"], "equivalent_to_modified_reference")
}
END_SECTION

START_SECTION(([EXTRA] variants without a peptide of their own in the length range are not searched))
{
  // E6A in EK, W48C in WTER: too short alone, long enough with a missed cleavage
  const vector<FASTAFile::FASTAEntry> db = {entry("P", "(6|A)(48|C)(10|K)(27|E)(12|Y)", P01)};
  map<string, string> r = reasons(db, settings());
  TEST_STRING_EQUAL(r["E6A"], "")   // MSDERAK, AKVLGFHQR
  TEST_STRING_EQUAL(r["W48C"], "")  // CMYKCTER, CTERHASGDFLKPIVEQNCTMYR
  ProSEPEFF::Settings s = settings();
  s.missed_cleavages = 0;
  r = reasons(db, s);
  TEST_STRING_EQUAL(r["E6A"], "no_distinguishing_peptide")
  TEST_STRING_EQUAL(r["W48C"], "no_distinguishing_peptide")
  // G10K cuts VLGFHQR into VLK and FHQR: both too short; K27E joins two segments: MPNASTICYWDLEEGFVR
  TEST_STRING_EQUAL(r["G10K"], "no_distinguishing_peptide")
  TEST_STRING_EQUAL(r["K27E"], "")
  TEST_STRING_EQUAL(r["H12Y"], "")
  // the joined peptide is too long
  s.peptide_max_length = 17;
  TEST_STRING_EQUAL(reasons(db, s)["K27E"], "no_distinguishing_peptide")
  // not checked without a minimum length (the default of Settings)
  s.peptide_min_length = 0;
  TEST_STRING_EQUAL(reasons(db, s)["K27E"], "")
  // the peptides of the first segment without the initial M: MSDER..., 8 residues, at most 7
  s = settings();
  s.missed_cleavages = 0;
  s.peptide_max_length = 7;
  const vector<FASTAFile::FASTAEntry> met = {entry("P", "(4|S)", "MADEGHLKAAAAAAAAR")};
  TEST_STRING_EQUAL(reasons(met, s)["E4S"], "")
  s.clip_nterm_methionine = false;
  TEST_STRING_EQUAL(reasons(met, s)["E4S"], "no_distinguishing_peptide")
  // that peptide ends before the variant
  s.clip_nterm_methionine = true;
  TEST_STRING_EQUAL(reasons({entry("P", "(4|S)", "AADEGHLKAAAAAAAAR")}, s)["E4S"], "no_distinguishing_peptide")
  // no maximum length
  s.peptide_max_length = 0;
  TEST_STRING_EQUAL(reasons(db, s)["H12Y"], "")
  // the protein without its initial M has the peptide that starts behind a new cleavage site there
  s = settings();
  TEST_STRING_EQUAL(reasons({entry("P", "(1|K)(1|T)", "MGQKGAHKLLDEVWR")}, s)["M1K"], "no_distinguishing_peptide")
  TEST_STRING_EQUAL(reasons({entry("P", "(1|K)(1|T)", "MGQKGAHKLLDEVWR")}, s)["M1T"], "")
  TEST_STRING_EQUAL(reasons({entry("P", "(1|K)", "MGELLDKGAHKLLDEVWR")}, s)["M1K"], "") // KGELLDK
  s.clip_nterm_methionine = false;
  TEST_STRING_EQUAL(reasons({entry("P", "(1|K)(1|T)", "MGQKGAHKLLDEVWR")}, s)["M1K"], "")
  // semi-specific: E6A has peptides of 7 residues only with a missed cleavage or a neighbouring segment
  s = settings();
  s.full_specificity = false;
  TEST_STRING_EQUAL(reasons(db, s)["E6A"], "")
  s.missed_cleavages = 0;
  r = reasons(db, s);
  TEST_STRING_EQUAL(r["E6A"], "no_distinguishing_peptide")
  TEST_STRING_EQUAL(r["H12Y"], "")
  // no cleavage: the whole protein, or without its initial M
  s = settings();
  s.enzyme = "no cleavage";
  for (const auto& [length, reason] : map<Size, string>{{15, "no_distinguishing_peptide"}, {16, ""}, {17, ""}, {18, "no_distinguishing_peptide"}})
  {
    s.peptide_min_length = s.peptide_max_length = length;
    TEST_STRING_EQUAL(reasons(met, s)["E4S"], reason)
  }
}
END_SECTION

START_SECTION(([EXTRA] residues of unknown mass))
{
  // no peptide with X is searched; a variant of X has no known mass shift (also with nulls)
  const string sequence = "MKAAGGSSTTKXPEPTIDEVLLKGGASTIDEGKR";
  vector<FASTAFile::FASTAEntry> db = {entry("P", "(12|A)(15|Y)(27|Y)", sequence)};
  ProSEPEFF::Settings s = settings(20);
  s.missed_cleavages = 0;
  ProSEPEFF peff;
  peff.addVariantWindows(db, s);
  const vector<ProSEPEFF::VariantStatus>& status = peff.getVariantStatus();
  ABORT_IF(status.size() != 3)
  TEST_STRING_EQUAL(status[0].variant, "X12A")
  TEST_STRING_EQUAL(status[0].reason, "unknown_residue")
  TEST_STRING_EQUAL(status[1].reason, "no_distinguishing_peptide")
  TEST_STRING_EQUAL(status[2].reason, "")
  TEST_EQUAL(peff.getLoci().size(), 1)
  string filename;
  NEW_TMP_FILE(filename)
  peff.storeVariantStatus(filename, {}, 0.01);
  ifstream in(filename);
  string line;
  getline(in, line);
  getline(in, line);
  TEST_STRING_EQUAL(line, "P\t12\tX12A\tsimple\tnot_searched\tunknown_residue\t\t0\t0\t0\t\t0\t\t\t\t\t\t")
}
END_SECTION

START_SECTION(([EXTRA] stop codons: not with a non-specific digestion, and not at a cleavage site))
{
  // F57*: HASGD (too short) or WTERHASGD; H79*: the protein ends with GWSADELK, which it has anyway
  const vector<FASTAFile::FASTAEntry> db = {entry("P", "(57|*)(79|*)", P01)};
  map<string, string> r = reasons(db, settings());
  TEST_STRING_EQUAL(r["F57*"], "")
  TEST_STRING_EQUAL(r["H79*"], "no_distinguishing_peptide")
  // semi-specific: ERHASGD starts at no cleavage site, so it needs the new end; the peptides that start at one are in the
  // protein as well
  ProSEPEFF::Settings s = settings();
  s.full_specificity = false;
  r = reasons(db, s);
  TEST_STRING_EQUAL(r["F57*"], "")
  TEST_STRING_EQUAL(r["H79*"], "no_distinguishing_peptide")
  // non-specific: the protein has every peptide that ends before the stop codon
  s.segment_decoys = false;
  TEST_STRING_EQUAL(reasons(db, s)["F57*"], "no_distinguishing_peptide")
}
END_SECTION

START_SECTION(([EXTRA] Settings::targets))
{
  vector<FASTAFile::FASTAEntry> db = {entry("sp|P11111|AAA_HUMAN", "(10|A)(12|Y)(57|*)", P01), entry("sp:P22222", "(10|A)(12|Y)", P01),
                                      entry("P33333", "(10|A)", P01), {"P44444", "\\VariantComplex=(3|5|)", P01}};
  const auto searched = [&db](const StringList& targets)
  {
    ProSEPEFF::Settings s = settings();
    s.targets = targets;
    ProSEPEFF peff;
    vector<FASTAFile::FASTAEntry> copy = db;
    const Size n = peff.addVariantWindows(copy, s);
    string names;
    for (const ProSEPEFF::VariantStatus& status : peff.getVariantStatus())
    {
      names += (names.empty() ? "" : " ") + status.protein + ":" + status.variant;
    }
    TEST_EQUAL(copy.size(), db.size() + n) // (only the variants asked for are recorded, and all proteins stay)
    return names;
  };
  TEST_STRING_EQUAL(searched({}), "sp|P11111|AAA_HUMAN:G10A sp|P11111|AAA_HUMAN:H12Y sp|P11111|AAA_HUMAN:F57* sp:P22222:G10A sp:P22222:H12Y P33333:G10A P44444:3-5|")
  TEST_STRING_EQUAL(searched({"P11111"}), "sp|P11111|AAA_HUMAN:G10A sp|P11111|AAA_HUMAN:H12Y sp|P11111|AAA_HUMAN:F57*")
  TEST_STRING_EQUAL(searched({"AAA_HUMAN:H12Y", "P33333"}), "sp|P11111|AAA_HUMAN:H12Y P33333:G10A")
  TEST_STRING_EQUAL(searched({"sp|P11111|AAA_HUMAN:57*", "sp:P22222:10A"}), "sp|P11111|AAA_HUMAN:F57* sp:P22222:G10A")
  TEST_STRING_EQUAL(searched({"sp:P22222"}), "sp:P22222:G10A sp:P22222:H12Y") // (P22222 is no variant)
  TEST_STRING_EQUAL(searched({"P44444"}), "P44444:3-5|")
  TEST_STRING_EQUAL(searched({"P1111", "P11111:G10S"}), "") // no part of an identifier, no such variant
  // two names of a protein; the residue that the variant replaces is optional, but has to be right
  TEST_STRING_EQUAL(searched({"P11111:G10A", "AAA_HUMAN:12Y", "sp|P11111|AAA_HUMAN:F57*"}), "sp|P11111|AAA_HUMAN:G10A sp|P11111|AAA_HUMAN:H12Y sp|P11111|AAA_HUMAN:F57*")
  TEST_STRING_EQUAL(searched({"P33333:G10A", "P11111:A10A"}), "P33333:G10A")
}
END_SECTION

START_SECTION(([EXTRA] Settings::targets: identifiers with colons, accessions that end like a variant))
{
  const auto searched = [](const StringList& targets)
  {
    ProSEPEFF::Settings s = settings();
    s.targets = targets;
    return reasons({entry("sp:P22222", "(10|A)", P01), entry("sp:Q8N8F7", "(12|Y)", P01)}, s);
  };
  TEST_EQUAL(searched({"P22222"}) == (map<string, string>{{"G10A", ""}}), true)
  TEST_EQUAL(searched({"sp:Q8N8F7"}) == (map<string, string>{{"H12Y", ""}}), true)
}
END_SECTION

START_SECTION(([EXTRA] no cleavage: the window is the whole protein, and there are no nulls))
{
  ProSEPEFF::Settings s = settings();
  s.enzyme = "no cleavage";
  s.peptide_min_length = 0;
  s.peptide_max_length = 10;
  vector<FASTAFile::FASTAEntry> db = {entry("P", "(50|A)", P01)};
  ProSEPEFF peff;
  peff.addVariantWindows(db, s);
  ABORT_IF(peff.find("P_VAR_E50A") == nullptr)
  TEST_EQUAL(peff.find("P_VAR_E50A")->length, 100)
  s.nulls = 20;
  db.resize(1);
  ProSEPEFF second;
  TEST_EXCEPTION(Exception::InvalidParameter, second.addVariantWindows(db, s))
}
END_SECTION

START_SECTION((const std::vector<Locus>& getLoci() const))
{
  // one segment and one mass shift are one locus: G71A and S73T (+14.0157), and G5A of the other protein, whose segment is the
  // same but for an I; S73Y has another mass shift, N39S is in another segment
  vector<FASTAFile::FASTAEntry> db = {entry("P", "(71|A)(73|T)(73|Y)(39|S)(57|*)", P01), entry("Q", "(5|A)", "AAAKGWSADEIKAAAK")};
  ProSEPEFF peff;
  TEST_EQUAL(peff.addVariantWindows(db, settings()), 6)
  const vector<ProSEPEFF::Locus>& loci = peff.getLoci();
  const vector<ProSEPEFF::VariantStatus>& status = peff.getVariantStatus();
  TEST_EQUAL(loci.size(), 3)
  ABORT_IF(loci.size() != 3 || status.size() != 6)
  TEST_STRING_EQUAL(loci[0].segment, "GWSADELK")
  TEST_REAL_SIMILAR(loci[0].shift, 14.01565)
  TEST_EQUAL(loci[0].variants.size(), 3) // G71A, S73T, G5A of Q (GWSADEIK)
  TEST_EQUAL(status[5].locus, 0)
  TEST_EQUAL(status[5].segment_position, 0)
  TEST_EQUAL(status[1].segment_position, 2)
  TEST_STRING_EQUAL(loci[1].segment, "GWSADELK")
  TEST_REAL_SIMILAR(loci[1].shift, residueMass('Y') - residueMass('S'))
  TEST_STRING_EQUAL(loci[2].segment, "THQPSANLDIK")
  TEST_EQUAL(status[4].locus, -1) // a stop codon
  for (const ProSEPEFF::Locus& locus : loci) { TEST_EQUAL(locus.nulls, 0) } // (none asked for)
  for (double q : peff.getLocusQValues()) { TEST_REAL_SIMILAR(q, -1.0) }
  // the mass shifts have the fixed modifications: S37C with carbamidomethylation
  ProSEPEFF::Settings s = settings();
  s.fixed_modifications = {"Carbamidomethyl (C)"};
  vector<FASTAFile::FASTAEntry> db_fixed = {entry("P", "(37|C)", P01)};
  ProSEPEFF fixed;
  fixed.addVariantWindows(db_fixed, s);
  ABORT_IF(fixed.getLoci().size() != 1)
  TEST_REAL_SIMILAR(fixed.getLoci()[0].shift, residueMass('C') + 57.021464 - residueMass('S'))
}
END_SECTION

START_SECTION(([EXTRA] Settings::nulls: which substitutions are nulls))
{
  // P: a locus with two variants (G71A, S73T) and three with one; Q: other variants of the segment of N39S, annotated but not
  // searched
  ProSEPEFF::Settings s = settings(20);
  s.variable_modifications = {"Oxidation (M)", "Phospho (S)"};
  s.fixed_modifications = {"Carbamidomethyl (C)"};
  s.targets = {"P"};
  const vector<FASTAFile::FASTAEntry> proteins = {entry("P", "(57|Y)(71|A)(73|T)(85|A)(39|S)", P01),
                                                  entry("Q", "(6|V)(8|F)", "AAAAKTHQPSANLDIKAAAR")}; // (T6V, Q8F)
  vector<FASTAFile::FASTAEntry> db = proteins;
  ProSEPEFF peff;
  TEST_EQUAL(peff.addVariantWindows(db, s), 5)
  const vector<ProSEPEFF::Locus>& loci = peff.getLoci();
  TEST_EQUAL(loci.size(), 4)
  const vector<Null> nulls = nullsOf(peff, db);
  TEST_EQUAL(db.size(), 2 + 5 + nulls.size())

  const vector<pair<Size, Size>> segments = segmentsOf(P01);
  const auto mass = [](char c) { return residueMass(c) + (c == 'C' ? 57.021464 : 0.0); };
  map<Int, vector<double>> shifts; // of the nulls of each locus
  for (const Null& null : nulls)
  {
    TEST_STRING_EQUAL(null.parent, "P")
    ABORT_IF(null.locus < 0 || null.locus >= static_cast<Int>(loci.size()))
    const double shift = mass(null.residue) - mass(null.reference);
    // in the segment of the locus, without changing the cleavage sites
    const auto segment = find_if(segments.begin(), segments.end(), [&](const pair<Size, Size>& x)
                                 { return x.first <= null.position && null.position < x.first + x.second; });
    TEST_STRING_EQUAL(P01.substr(segment->first, segment->second), loci[null.locus].segment)
    string mutated = P01;
    mutated[null.position] = null.residue;
    TEST_EQUAL(segmentsOf(mutated) == segments, true)
    // not the mass, and no variant or searched modification of the residue: another shift than every annotated variant
    TEST_EQUAL(fabs(shift) >= 0.02, true)
    for (const ProSEPEFF::Locus& locus : loci)
    {
      if (locus.segment == loci[null.locus].segment) { TEST_EQUAL(fabs(shift - locus.shift) >= 0.02, true) }
    }
    if (loci[null.locus].segment == "THQPSANLDIK") // T6V and Q8F of the other protein: annotated, so perhaps in the sample
    {
      TEST_EQUAL(fabs(shift - (mass('V') - mass('T'))) >= 0.02, true)
      TEST_EQUAL(fabs(shift - (mass('F') - mass('Q'))) >= 0.02, true)
    }
    TEST_EQUAL((null.reference == 'N' && null.residue == 'D') || (null.reference == 'Q' && null.residue == 'E')
               || (null.reference == 'D' && null.residue == 'N') || (null.reference == 'E' && null.residue == 'Q'), false)
    shifts[null.locus].push_back(shift);
  }
  for (Size k = 0; k < loci.size(); ++k)
  {
    TEST_EQUAL(loci[k].nulls, 20)
    const vector<double>& of_locus = shifts[static_cast<Int>(k)];
    // the locus of G71A and S73T: pairs of substitutions with one mass shift, where the segment has them
    const bool pairs = loci[k].variants.size() == 2;
    TEST_EQUAL(of_locus.size() > 20 && of_locus.size() <= 40, pairs)
    TEST_EQUAL(pairs || massShifts(of_locus) == 20, true)
  }
  // the loci of one segment share no mass shift
  for (const Null& a : nulls)
  {
    for (const Null& b : nulls)
    {
      if (a.locus < b.locus && loci[a.locus].segment == loci[b.locus].segment)
      {
        TEST_EQUAL(fabs(mass(a.residue) - mass(a.reference) - mass(b.residue) + mass(b.reference)) >= 0.02, true)
      }
    }
  }

  // the same nulls every time
  vector<FASTAFile::FASTAEntry> again = proteins;
  ProSEPEFF second;
  second.addVariantWindows(again, s);
  TEST_EQUAL(again == db, true)

  // the windows of the variants are the same without nulls, and first
  ProSEPEFF::Settings without = s;
  without.nulls = 0;
  vector<FASTAFile::FASTAEntry> db_without = proteins;
  ProSEPEFF none;
  none.addVariantWindows(db_without, without);
  TEST_EQUAL(equal(db_without.begin(), db_without.end(), db.begin()), true)
  TEST_EQUAL(nullsOf(none, db_without).empty(), true)

  // as many decoy windows as target windows, those of nulls marked
  const Size targets = peff.size();
  vector<FASTAFile::FASTAEntry> with_decoys = db;
  for (const FASTAFile::FASTAEntry& e : db) { with_decoys.push_back({"DECOY_" + e.identifier, "", string(e.sequence.rbegin(), e.sequence.rend())}); }
  peff.addDecoys(with_decoys, "DECOY_");
  TEST_EQUAL(peff.size(), 2 * targets)
  Size decoy_nulls = 0;
  for (const FASTAFile::FASTAEntry& e : with_decoys)
  {
    const ProSEPEFF::Window* w = peff.find(e.identifier);
    decoy_nulls += w != nullptr && w->decoy && w->null;
  }
  TEST_EQUAL(decoy_nulls, nulls.size())
  TEST_EQUAL(peff.size(true), targets)
  TEST_EQUAL(peff.size(false), targets)
}
END_SECTION

START_SECTION(([EXTRA] no null has the mass of a searched modification of its residue, or of deamidation))
{
  // as many nulls as the segment has, so all that can be drawn
  for (const string& variant : {string("(39|S)"), string("(73|Y)")})
  {
    ProSEPEFF::Settings s = settings(20);
    s.variable_modifications = {"Acetyl (S)", "Methyl (D)"}; // S -> E, D -> E
    set<string> drawn;
    for (;; ++s.nulls)
    {
      vector<FASTAFile::FASTAEntry> db = {entry("P", variant, P01)};
      ProSEPEFF peff;
      peff.addVariantWindows(db, s);
      if (peff.getLoci()[0].nulls == 0) { break; }
      drawn.clear();
      for (const Null& n : nullsOf(peff, db)) { drawn.insert(string(1, n.reference) + StringUtils::toStr(n.position + 1) + n.residue); }
    }
    TEST_EQUAL(drawn.size() > 20, true)
    for (const string excluded : {"S37E", "S73E", "D41E", "D75E", "N39D", "Q35E", "I42L"}) { TEST_EQUAL(drawn.count(excluded), 0) }
  }
}
END_SECTION

START_SECTION(([EXTRA] the nulls are the substitutions nearest to the variants))
{
  const auto draw = [](const string& variants, const Size nulls)
  {
    vector<FASTAFile::FASTAEntry> db = {entry("P", variants, P01)};
    ProSEPEFF peff;
    peff.addVariantWindows(db, settings(nulls));
    set<pair<Size, char>> drawn; // (distance to the residue 55, substitution)
    for (const Null& n : nullsOf(peff, db)) { drawn.emplace(n.position, n.residue); }
    return drawn;
  };
  // of the ordinary ones, at the residue or the next ones, wherever it is in HASGDFLKPIVEQNCTMYR (52-70)
  for (const Size position : {Size(52), Size(53), Size(61), Size(68)})
  {
    const auto drawn = draw("(" + StringUtils::toStr(position) + "|G)", 20);
    TEST_EQUAL(drawn.size(), 20)
    for (const auto& [p, residue] : drawn) { TEST_EQUAL(p + 1 >= position - 1 && p + 1 <= position + 1, true) }
  }
  // of those that add a cleavage site (all that can be drawn: with as many nulls as there are), none that is left is nearer
  set<pair<Size, char>> all;
  for (Size nulls = 11; ; ++nulls)
  {
    const auto drawn = draw("(55|K)", nulls);
    if (drawn.empty()) { break; }
    all = drawn;
  }
  TEST_EQUAL(all.size() > 20, true)
  const auto distance = [](const Size p) { return p > 54 ? p - 54 : 54 - p; };
  const auto drawn = draw("(55|K)", 10);
  TEST_EQUAL(drawn.size(), 10)
  Size farthest = 0, nearest_left = 100;
  for (const auto& x : all) { (drawn.count(x) > 0 ? farthest : nearest_left) = drawn.count(x) > 0 ? max(farthest, distance(x.first)) : min(nearest_left, distance(x.first)); }
  TEST_EQUAL(farthest <= nearest_left, true)
}
END_SECTION

START_SECTION(([EXTRA] variants that no hit could count for are not tested))
{
  string filename;
  NEW_TMP_FILE(filename)
  // without a missed cleavage, G55K has the peptide DFLKPIVEQNCTMYR of its own, but none with K55 (HASK is too short)
  ProSEPEFF::Settings s = settings(10);
  s.missed_cleavages = 0;
  auto rows = tableOf({entry("P", "(55|K)(71|A)", P01)}, s, filename);
  TEST_STRING_EQUAL(rows["G55K"]["status"], "searched")
  TEST_STRING_EQUAL(rows["G55K"]["variant_fdr"], "not_testable")
  TEST_STRING_EQUAL(rows["G71A"]["variant_fdr"], "tested")
  s.missed_cleavages = 1;
  TEST_STRING_EQUAL(tableOf({entry("P", "(55|K)", P01)}, s, filename)["G55K"]["variant_fdr"], "tested")
  // K78Q: 0.036 Da from the reference peptide with a missed cleavage, and no peptide ends there
  TEST_STRING_EQUAL(tableOf({entry("P", "(78|Q)", P01)}, s, filename)["K78Q"]["variant_fdr"], "not_testable")
  // nor is K <-> Q a null (Asp-N: K and Q leave the sites as they are; as many nulls as there are)
  s.enzyme = "Asp-N";
  Size most = 0;
  for (s.nulls = 10; ; ++s.nulls)
  {
    vector<FASTAFile::FASTAEntry> db = {entry("P", "(62|G)", P01)};
    ProSEPEFF peff;
    peff.addVariantWindows(db, s);
    if (peff.getLoci()[0].nulls == 0) { break; }
    most = s.nulls;
    for (const Null& n : nullsOf(peff, db)) { TEST_EQUAL(fabs(n.shift) > 0.05, true) }
  }
  TEST_EQUAL(most > 20, true)
}
END_SECTION

START_SECTION(([EXTRA] the nulls of a variant that adds a cleavage site add one, too))
{
  // 1 if the substitution adds a cleavage site, 0 if it keeps them, 2 otherwise
  const auto change = [](const Null& n)
  {
    string mutated = P01;
    mutated[n.position] = n.residue;
    const vector<pair<Size, Size>> before = segmentsOf(P01), after = segmentsOf(mutated);
    return after == before ? 0 : after.size() > before.size() ? 1 : 2;
  };
  const auto draw = [&](const string& variants, const Size nulls)
  {
    vector<FASTAFile::FASTAEntry> db = {entry("P", variants, P01)};
    ProSEPEFF peff;
    peff.addVariantWindows(db, settings(nulls));
    map<Int, map<int, set<pair<Size, char>>>> drawn; // locus -> change -> substitutions
    for (Size k = 0; k < peff.getLoci().size(); ++k) { TEST_EQUAL(peff.getLoci()[k].nulls == 0 || peff.getLoci()[k].nulls == nulls, true) }
    for (const Null& n : nullsOf(peff, db)) { drawn[n.locus][change(n)].emplace(n.position, n.residue); }
    return drawn;
  };
  // HASGDFLKPIVEQNCTMYR (19 residues): G55K cuts it, A53V and K59N do not
  auto drawn = draw("(55|K)(53|V)(59|N)", 20);
  TEST_EQUAL(drawn.size(), 3)
  TEST_EQUAL(drawn[0].size() == 1 && drawn[0][1].size() == 20, true)
  TEST_EQUAL(drawn[1].size() == 1 && drawn[1][0].size() == 20, true)
  TEST_EQUAL(drawn[2].size() == 1 && drawn[2][0].size() == 20, true)
  // not enough of them (at most K and R at 18 positions, and another residue than P after the K of KP): not tested
  drawn = draw("(55|K)(53|V)", 60);
  TEST_EQUAL(drawn.count(0), 0)
  TEST_EQUAL(drawn[1].size() == 1 && drawn[1][0].size() == 60, true)
  // a short segment (GWSADELK) without enough of them: the other ones
  drawn = draw("(75|K)", 20);
  TEST_EQUAL(drawn[0].size() == 1 && drawn[0][0].size() == 20, true)
  drawn = draw("(75|K)", 5);
  TEST_EQUAL(drawn[0].size() == 1 && drawn[0][1].size() == 5, true)
  // a variant that removes a site: those that keep them
  drawn = draw("(70|S)", 20);
  TEST_EQUAL(drawn[0].size() == 1 && drawn[0][0].size() >= 20, true)
  // only the loci that need them count for the number of nulls
  drawn = draw("(55|K)(53|V)", 100);
  TEST_EQUAL(drawn[1][0].size(), 100)
  // "short" is up to 15 residues
  for (const string& segment : {string("GDSFLLIVEQNYAMR"), string("GDSFLLIVEQNYAEMR")})
  {
    vector<FASTAFile::FASTAEntry> db = {entry("P", "(9|K)", "MKK" + segment + "AAAAAAAK")};
    ProSEPEFF peff;
    peff.addVariantWindows(db, settings(40));
    TEST_EQUAL(peff.getLoci()[0].nulls, segment.size() == 15 ? 40 : 0)
  }
  // two variants of a locus, A6K and A10K: a null has two substitutions as well
  for (const auto& [nulls, substitutions] : map<Size, Size>{{10, 20}, {20, 0}})
  {
    vector<FASTAFile::FASTAEntry> db = {entry("P", "(6|K)(10|K)", "MKKGDAFLLAGIVEQNCTMYGRAAAK")};
    ProSEPEFF peff;
    peff.addVariantWindows(db, settings(nulls));
    TEST_EQUAL(peff.getLoci().size(), 1)
    TEST_EQUAL(peff.getLoci()[0].nulls, substitutions / 2)
    TEST_EQUAL(nullsOf(peff, db).size(), substitutions)
  }
  // every null has a peptide in the length range: without a missed cleavage, K or R at the first positions gives none
  {
    ProSEPEFF::Settings s = settings(15);
    s.missed_cleavages = 0;
    vector<FASTAFile::FASTAEntry> db = {entry("P", "(12|K)", "MKKHASGDFLGAIVEQNCTMYRGWSADELK")};
    ProSEPEFF peff;
    peff.addVariantWindows(db, s);
    TEST_EQUAL(peff.getLoci()[0].nulls, 15)
    const vector<Null> nulls = nullsOf(peff, db);
    TEST_EQUAL(nulls.size(), 15)
    for (const Null& n : nulls) { TEST_EQUAL(n.position >= 9, true) } // (HASGDFK has 7 residues)
  }
}
END_SECTION

START_SECTION(([EXTRA] nulls of a segment of several proteins))
{
  const auto parents = [](const vector<FASTAFile::FASTAEntry>& proteins, const StringList& targets)
  {
    ProSEPEFF::Settings s = settings(20);
    s.targets = targets;
    vector<FASTAFile::FASTAEntry> db = proteins;
    ProSEPEFF peff;
    peff.addVariantWindows(db, s);
    TEST_EQUAL(peff.getLoci().size(), 1)
    map<string, set<string>> out; // the substitutions of every protein, by residue and position in the segment
    for (const Null& n : nullsOf(peff, db))
    {
      const Size start = n.parent == "P" ? 70 : 4;
      out[n.parent].insert(string(1, n.reference == 'I' ? 'L' : n.reference) + StringUtils::toStr(n.position - start) + n.residue);
    }
    return out;
  };
  // GWSADELK in P, GWSADEIK in Q: with other neighbours, so other peptides with a missed cleavage. The nulls are in both, as
  // the variant is
  const vector<FASTAFile::FASTAEntry> two = {entry("Q", "(5|A)", "AAAKGWSADEIKAAAK"), entry("P", "(71|A)", P01)};
  auto nulls = parents(two, {});
  TEST_EQUAL(nulls["P"].size(), 20)
  TEST_EQUAL(nulls["P"] == nulls["Q"], true)
  // only in the protein that is searched
  nulls = parents(two, {"P"});
  TEST_EQUAL(nulls["P"].size(), 20)
  TEST_EQUAL(nulls.size(), 1)
  // the same peptides in both: once
  nulls = parents({entry("P", "(71|A)", P01), entry("P2", "(71|A)", P01)}, {});
  TEST_EQUAL(nulls["P"].size(), 20)
  TEST_EQUAL(nulls.size(), 1)
  // the same neighbours before it, others behind it
  {
    vector<FASTAFile::FASTAEntry> db = {entry("P", "(71|A)", P01), entry("Q", "(71|A)", P01.substr(0, 78) + "AAAAAAAAK")};
    ProSEPEFF peff;
    peff.addVariantWindows(db, settings(20));
    map<string, Size> n;
    for (const Null& null : nullsOf(peff, db)) { ++n[null.parent]; }
    TEST_EQUAL(n["P"], 20)
    TEST_EQUAL(n["Q"], 20)
  }
  // twice in a protein with the same neighbours
  {
    vector<FASTAFile::FASTAEntry> db = {entry("P", "(2|D)(6|D)", "QGMKQGMK")};
    ProSEPEFF peff;
    peff.addVariantWindows(db, settings(20));
    TEST_EQUAL(peff.getLoci().size(), 1)
    TEST_EQUAL(nullsOf(peff, db).size(), 40)
  }
  // GCEK has a searched peptide in A, but in B only with K4T, which joins it to the next segment: the nulls have none there
  {
    vector<FASTAFile::FASTAEntry> db = {entry("A", "(9|W)", "AELLRGCEKQYVLK"), entry("B", "(4|T)", "GCEKRSRGGGLLLAAVVK")};
    ProSEPEFF peff;
    peff.addVariantWindows(db, settings(20));
    ABORT_IF(peff.getLoci().size() != 2)
    TEST_EQUAL(peff.getVariantStatus()[1].searched, true)
    Size of_b = 0;
    for (const Null& n : nullsOf(peff, db)) { of_b += n.locus == 1; }
    TEST_EQUAL(of_b, 0)
    TEST_EQUAL(peff.getLoci()[1].nulls, 0)
  }
}
END_SECTION

START_SECTION(([EXTRA] loci without enough nulls are not tested))
{
  // AAAAAAAAK has 16 mass shifts at most: too few for 20 nulls, enough for 10
  const vector<FASTAFile::FASTAEntry> proteins = {entry("P", "(12|V)(71|A)", "MKAAAAAAAAAAAAAK" + P01)};
  const auto nulls_of = [&proteins](const ProSEPEFF::Settings& s)
  {
    vector<FASTAFile::FASTAEntry> db = proteins;
    ProSEPEFF peff;
    peff.addVariantWindows(db, s);
    vector<Size> out;
    for (const ProSEPEFF::Locus& locus : peff.getLoci()) { out.push_back(locus.nulls); }
    TEST_EQUAL(peff.getVariantStatus()[0].searched && peff.getVariantStatus()[1].searched, true) // (searched anyway)
    return out;
  };
  TEST_EQUAL(nulls_of(settings(20)) == vector<Size>({0, 20}), true)
  TEST_EQUAL(nulls_of(settings(10)) == vector<Size>({10, 10}), true)

  // a locus that is not tested gets no q-value, whatever matches it
  {
    vector<FASTAFile::FASTAEntry> db = proteins;
    ProSEPEFF peff;
    peff.addVariantWindows(db, settings(20));
    const Int shift = static_cast<Int>(peff.find("P_VAR_A12V")->shift);
    PeptideIdentificationList ids;
    ids.push_back(spectrum({hit("AAAAAAAAAVAAAK", 8.0, {PeptideEvidence("P_VAR_A12V", 2 - shift, 15 - shift, 'K', 'M')})}));
    vector<ProteinIdentification> none;
    peff.mapToParents(none, ids);
    TEST_STRING_EQUAL(ids[0].getHits()[0].getMetaValue(ProSEPEFF::variantMetaValue()).toString(), "P:A12V")
    TEST_REAL_SIMILAR(peff.getLocusQValues()[0], -1.0)
    string filename;
    NEW_TMP_FILE(filename)
    peff.storeVariantStatus(filename, {&ids}, 0.01);
    ifstream in(filename);
    string line;
    getline(in, line);
    getline(in, line);
    vector<string> values;
    StringUtils::split(line, '\t', values);
    ABORT_IF(values.size() < 15)
    TEST_STRING_EQUAL(values[7], "1")              // psms
    TEST_STRING_EQUAL(values[13], "too_few_nulls") // variant_fdr
    TEST_STRING_EQUAL(values[14], "")              // variant_q
  }
  // two loci of the segment need twice as many
  {
    vector<FASTAFile::FASTAEntry> db = {entry("P", "(12|V)(13|G)", "MKAAAAAAAAAAAAAK" + P01)};
    ProSEPEFF peff;
    peff.addVariantWindows(db, settings(10));
    TEST_EQUAL(peff.getLoci().size(), 2)
    for (const ProSEPEFF::Locus& locus : peff.getLoci()) { TEST_EQUAL(locus.nulls, 0) }
  }
  // EK is too short for the search. K7A joins it to the next segment, but no null has a peptide in the length range: any match
  // of the variant would win, so it is not tested
  {
    vector<FASTAFile::FASTAEntry> db = {entry("P", "(7|A)", P01)};
    ProSEPEFF::Settings s = settings(5);
    s.missed_cleavages = 0;
    ProSEPEFF peff;
    peff.addVariantWindows(db, s);
    TEST_EQUAL(peff.getVariantStatus()[0].searched, true)
    TEST_EQUAL(peff.getLoci()[0].nulls, 0)
  }
  // EGFVR likewise; its own first residue is not in a searched peptide either
  {
    vector<FASTAFile::FASTAEntry> db = {entry("P", "(32|G)", P01)};
    ProSEPEFF::Settings s = settings(5);
    s.missed_cleavages = 0;
    ProSEPEFF peff;
    peff.addVariantWindows(db, s);
    TEST_EQUAL(peff.getVariantStatus()[0].searched, true)
    TEST_EQUAL(peff.getLoci()[0].nulls, 0)
  }
  // with a missed cleavage, or as the last segment of the protein, after a longer one
  {
    vector<FASTAFile::FASTAEntry> db = {entry("P", "(20|G)", "MKAGHASGDFLKPIVEQNRWTE")};
    ProSEPEFF peff;
    peff.addVariantWindows(db, settings(20));
    TEST_EQUAL(peff.getVariantStatus()[0].searched, true)
    TEST_EQUAL(peff.getLoci()[0].nulls, 20)
  }

  // A segment of 45 residues, too long for the search. F12K cuts it, so the variant has a peptide in the length range, as have
  // its nulls, which cut it as well. Y14G has no peptide, except in a semi-specific search.
  const string rest = "GASTVLNDQEFHYWMPGASTVLNDQEFHYWMPGASTVLNDQEFHR";
  vector<FASTAFile::FASTAEntry> db = {entry("P", "(12|K)(14|G)", "K" + rest)};
  ProSEPEFF::Settings s = settings(5);
  ProSEPEFF peff;
  peff.addVariantWindows(db, s);
  ABORT_IF(peff.getVariantStatus().size() != 2)
  TEST_EQUAL(peff.getVariantStatus()[0].searched, true)
  TEST_STRING_EQUAL(peff.getVariantStatus()[1].reason, "no_distinguishing_peptide")
  ABORT_IF(peff.getLoci().size() != 1)
  TEST_EQUAL(peff.getLoci()[0].nulls, 5)
  for (const Null& n : nullsOf(peff, db)) { TEST_EQUAL(n.residue == 'K' || n.residue == 'R', true) }
  s.full_specificity = false;
  vector<FASTAFile::FASTAEntry> db_semi = {entry("P", "(14|G)", "K" + rest)};
  ProSEPEFF semi;
  semi.addVariantWindows(db_semi, s);
  TEST_EQUAL(semi.getVariantStatus()[0].searched, true)
  TEST_EQUAL(semi.getLoci()[0].nulls, 5)
  s.full_specificity = true;

  // no segments: not possible
  s.segment_decoys = false;
  vector<FASTAFile::FASTAEntry> unspecific = proteins;
  ProSEPEFF no_segments;
  TEST_EXCEPTION(Exception::InvalidParameter, no_segments.addVariantWindows(unspecific, s))
}
END_SECTION

START_SECTION((static std::vector<double> competitionQValues(const std::vector<std::pair<double, double>>& scores, Size nulls)))
{
  // in the order of the higher score: W 9, W 8, L 7, W 6 (a tie of a winning and a losing locus at 6: the losing one first)
  //                      estimates:  1/20, 1/40, 2/40, L 3/40, W 3/60
  const vector<pair<double, double>> scores = {{8, 1}, {6, 2}, {-INF, -INF}, {9, -INF}, {3, 7}, {6, 6}};
  const vector<double> q = ProSEPEFF::competitionQValues(scores, 20);
  TEST_EQUAL(q.size(), 6)
  TEST_REAL_SIMILAR(q[3], 1.0 / 40)  // 1/20 on its own, 1/40 with the next
  TEST_REAL_SIMILAR(q[0], 1.0 / 40)
  TEST_REAL_SIMILAR(q[1], 3.0 / 60)
  TEST_REAL_SIMILAR(q[4], 1.0)       // beaten by a null
  TEST_REAL_SIMILAR(q[5], 1.0)       // a tie loses
  TEST_REAL_SIMILAR(q[2], -1.0)      // no match at all: neither winning nor losing
  // a single variant: 5 % with 20 nulls, not with 19
  TEST_EQUAL(ProSEPEFF::competitionQValues({{5, 1}}, 20)[0] <= 0.05, true)
  TEST_EQUAL(ProSEPEFF::competitionQValues({{5, 1}}, 19)[0] <= 0.05, false)
  // at most 1, also for a winner below many losing loci
  TEST_REAL_SIMILAR(ProSEPEFF::competitionQValues({{1, 0}, {0, 2}, {0, 3}, {0, 4}}, 2)[0], 1.0)
  TEST_EQUAL(ProSEPEFF::competitionQValues({}, 20).empty(), true)
}
END_SECTION

START_SECTION(([EXTRA] competitionQValues() holds the FDR when variants and nulls are matched alike))
{
  // Panels of 50 loci with 20 nulls. False matches: exponential scores, with a rate per locus that differs a lot (abundant and
  // rare proteins). None of the variants present: how often is anything reported at 5 %? With 5 present: the FDR and the power.
  mt19937_64 rng(7);
  const auto uniform = [&rng]() { return (static_cast<double>(rng() >> 11) + 0.5) / 9007199254740992.0; };
  const Size panels = 4000, loci = 50, nulls = 20;
  Size any = 0, found = 0;
  double fdp = 0.0;
  for (Size present : {0, 5})
  {
    for (Size panel = 0; panel < panels; ++panel)
    {
      vector<pair<double, double>> scores(loci);
      for (Size k = 0; k < loci; ++k)
      {
        const double level = 4.0 * uniform(); // of the locus
        const auto match = [&]() { return uniform() < 0.3 ? level - log(uniform()) : -INF; };
        scores[k].first = match();
        scores[k].second = match();
        for (Size n = 1; n < nulls; ++n) { scores[k].second = max(scores[k].second, match()); }
        if (k < present) { scores[k].first = max(scores[k].first, 12.0 - log(uniform())); }
      }
      const vector<double> q = ProSEPEFF::competitionQValues(scores, nulls);
      Size right = 0, wrong = 0;
      for (Size k = 0; k < loci; ++k)
      {
        if (q[k] >= 0.0 && q[k] <= 0.05) { (k < present ? right : wrong) += 1; }
      }
      if (present == 0) { any += wrong > 0; }
      else
      {
        found += right;
        fdp += wrong == 0 ? 0.0 : static_cast<double>(wrong) / static_cast<double>(wrong + right);
      }
    }
  }
  const double false_panels = static_cast<double>(any) / panels, fdr = fdp / panels, power = static_cast<double>(found) / (5.0 * panels);
  STATUS("panels without a true variant that report one: " << false_panels << "; FDR with 5: " << fdr << ", found: " << power)
  TEST_EQUAL(false_panels > 0.02 && false_panels < 0.06, true) // (standard error 0.0034)
  TEST_EQUAL(fdr < 0.055, true)
  TEST_EQUAL(power > 0.95, true)
}
END_SECTION

START_SECTION(([EXTRA] mapToParents() with nulls: scores of the loci, no hit of a null left))
{
  vector<FASTAFile::FASTAEntry> db = {entry("P", "(71|A)(39|S)", P01)};
  ProSEPEFF peff;
  TEST_EQUAL(peff.addVariantWindows(db, settings(20)), 2)
  vector<FASTAFile::FASTAEntry> all = db;
  for (const FASTAFile::FASTAEntry& e : db) { all.push_back({"DECOY_" + e.identifier, "", e.sequence}); }
  peff.addDecoys(all, "DECOY_");

  // the evidence of a peptide in a window
  const auto evidence = [&](const string& window, Size begin, Size end) // [begin, end) on the protein
  {
    const Int shift = static_cast<Int>(peff.find(window)->shift);
    return PeptideEvidence(window, static_cast<Int>(begin) - shift, static_cast<Int>(end) - 1 - shift, 'R', 'H');
  };
  const string variant = "P_VAR_G71A";
  string null_of_first, null_of_second, null_peptide; // a null window of each locus
  for (const FASTAFile::FASTAEntry& e : db)
  {
    const ProSEPEFF::Window* w = peff.find(e.identifier);
    if (w == nullptr || !w->null) { continue; }
    if (w->locus == 0 && null_of_first.empty())
    {
      null_of_first = e.identifier;
      null_peptide = e.sequence.substr(70 - w->shift, 8);
    }
    if (w->locus == 1) { null_of_second = e.identifier; }
  }
  ABORT_IF(null_of_first.empty() || null_of_second.empty())

  const PeptideHit variant_hit = hit("AWSADELK", 3.0, {evidence(variant, 70, 78)});
  const PeptideHit null_hit = hit(null_peptide, 5.0, {evidence(null_of_first, 70, 78)});
  const PeptideHit reference_hit = hit("GWSADELK", 4.0, {PeptideEvidence("P", 70, 77, 'R', 'H')});
  PeptideHit null_decoy = hit("LEDASWGK", 6.0, {evidence("DECOY_" + null_of_first, 70, 78)});
  null_decoy.setMetaValue("target_decoy", "decoy");

  PeptideIdentificationList ids;
  ids.push_back(spectrum({null_hit, variant_hit, reference_hit}));  // 0: the null wins; the others move up
  ids.push_back(spectrum({null_hit}));                              // 1: nothing left
  ids.push_back(spectrum({null_decoy, reference_hit}));             // 2: the decoy of a null
  PeptideHit shared = null_hit;                                      // 3: a peptide that a protein holds as well: no null
  shared.setPeptideEvidences({PeptideEvidence("P", 70, 77, 'R', 'H'), evidence(null_of_first, 70, 78)});
  shared.setScore(50.0);
  ids.push_back(spectrum({shared}));
  PeptideHit beside = reference_hit;                                 // 4: a peptide of the window beside the variant
  beside.setScore(60.0);
  beside.setPeptideEvidences({PeptideEvidence("P", 71, 77, 'G', 'H'), evidence(null_of_first, 78, 91)});
  ids.push_back(spectrum({beside}));
  vector<ProteinIdentification> proteins(1);
  vector<ProteinHit> protein_hits;
  for (const string& accession : {null_of_first, variant, string("DECOY_") + null_of_first})
  {
    ProteinHit protein;
    protein.setAccession(accession);
    protein_hits.push_back(protein);
  }
  proteins[0].setHits(protein_hits);

  peff.mapToParents(proteins, ids);
  TEST_EQUAL(ids.size(), 4)
  ABORT_IF(ids.size() != 4)
  TEST_EQUAL(ids[0].getHits().size(), 2)
  TEST_STRING_EQUAL(ids[0].getHits()[0].getSequence().toString(), "AWSADELK")
  TEST_EQUAL(ids[0].getHits()[0].getRank(), 0)
  TEST_EQUAL(ids[0].getHits()[1].getRank(), 1)
  TEST_STRING_EQUAL(ids[0].getHits()[0].getMetaValue(ProSEPEFF::variantMetaValue()).toString(), "P:G71A")
  TEST_EQUAL(ids[1].getHits().size(), 1) // the reference
  TEST_EQUAL(ids[2].getHits().size(), 1)
  TEST_EQUAL(ids[2].getHits()[0].getPeptideEvidences().size(), 1)
  TEST_STRING_EQUAL(ids[2].getHits()[0].getPeptideEvidences()[0].getProteinAccession(), "P")
  for (const PeptideIdentification& id : ids)
  {
    for (const PeptideHit& h : id.getHits())
    {
      for (const PeptideEvidence& e : h.getPeptideEvidences()) { TEST_EQUAL(e.getProteinAccession().find("_NULL_"), string::npos) }
    }
  }
  TEST_EQUAL(proteins[0].getHits().size(), 1) // the protein of the variant window
  TEST_STRING_EQUAL(proteins[0].getHits()[0].getAccession(), "P")

  // only the best hit of a spectrum counts: the null has 5 (not its decoy's 6, not 50, not 60), the variant nothing
  vector<double> q = peff.getLocusQValues();
  TEST_REAL_SIMILAR(q[0], 1.0)
  TEST_REAL_SIMILAR(q[1], -1.0)
  // a second run with the variant at 4.5: still below the null of the first run
  PeptideHit better = variant_hit;
  better.setScore(4.5);
  PeptideIdentificationList run2;
  run2.push_back(spectrum({better}));
  peff.mapToParents(proteins, run2);
  TEST_REAL_SIMILAR(peff.getLocusQValues()[0], 1.0)
  // a third one, at 5.5: it wins. A peptide of a variant window without the variant residue (LDIK next to N39S) does not count
  better.setScore(5.5);
  PeptideIdentificationList run3;
  run3.push_back(spectrum({better}));
  run3.push_back(spectrum({hit("LDIK", 99.0, {evidence("P_VAR_N39S", 39, 43)})}));
  peff.mapToParents(proteins, run3);
  q = peff.getLocusQValues();
  TEST_REAL_SIMILAR(q[0], 0.05)
  TEST_REAL_SIMILAR(q[1], -1.0)
  // a score of which lower is better
  PeptideIdentification lower = spectrum({hit("THQPSASLDIK", 0.5, {evidence("P_VAR_N39S", 32, 43)})});
  lower.setHigherScoreBetter(false);
  PeptideIdentificationList run4;
  run4.push_back(lower);
  peff.mapToParents(proteins, run4);
  TEST_REAL_SIMILAR(peff.getLocusQValues()[1], 1.0 / 40)

  // with the matched ions of the hits: their number over the square root of the peptide length, not the search engine score
  vector<FASTAFile::FASTAEntry> again = {entry("P", "(71|A)(39|S)", P01)};
  ProSEPEFF by_ions;
  by_ions.addVariantWindows(again, settings(20)); // (the same windows)
  const auto matched = [](PeptideHit h, int prefix, int suffix)
  {
    h.setMetaValue(Constants::UserParam::MATCHED_PREFIX_IONS, prefix);
    h.setMetaValue(Constants::UserParam::MATCHED_SUFFIX_IONS, suffix);
    return h;
  };
  PeptideIdentificationList run5;
  run5.push_back(spectrum({matched(variant_hit, 5, 7)})); // 12 / sqrt(8) = 4.24
  run5.push_back(spectrum({matched(null_hit, 4, 7)}));    // 3.89 (search engine score: 5 against 3 of the variant)
  const string longer = sequenceOf(again, null_of_second).substr(32 - by_ions.find(null_of_second)->shift, 11);
  run5.push_back(spectrum({matched(hit(longer, 9.0, {evidence(null_of_second, 32, 43)}), 7, 7)})); // 14 / sqrt(11) = 4.22: ranks below
  by_ions.mapToParents(proteins, run5);
  TEST_REAL_SIMILAR(by_ions.getLocusQValues()[0], 1.0 / 20)
  TEST_REAL_SIMILAR(by_ions.getLocusQValues()[1], 1.0)

  const auto fresh = [&proteins](PeptideIdentificationList& list) // the q-values after the hits of one run (which it maps)
  {
    vector<FASTAFile::FASTAEntry> copy = {entry("P", "(71|A)(39|S)", P01)};
    ProSEPEFF p;
    p.addVariantWindows(copy, settings(20));
    p.mapToParents(proteins, list);
    return p.getLocusQValues();
  };
  // a peptide of a variant and of a null of another locus: the variant's, for its own locus only
  PeptideIdentificationList both;
  both.push_back(spectrum({hit("AWSADELK", 3.0, {evidence(variant, 70, 78), evidence(null_of_second, 32, 43)})}));
  q = fresh(both);
  TEST_EQUAL(both.size(), 1)
  ABORT_IF(both.size() != 1)
  TEST_STRING_EQUAL(both[0].getHits()[0].getMetaValue(ProSEPEFF::variantMetaValue()).toString(), "P:G71A")
  TEST_REAL_SIMILAR(q[0], 0.05)
  TEST_REAL_SIMILAR(q[1], -1.0)
  // a null at the second rank does not count
  PeptideIdentificationList second_rank;
  second_rank.push_back(spectrum({reference_hit, hit(longer, 2.0, {evidence(null_of_second, 32, 43)})}));
  q = fresh(second_rank);
  TEST_REAL_SIMILAR(q[1], -1.0)
  TEST_EQUAL(second_rank[0].getHits().size(), 1)
  // a score of which lower is better: the variant wins with 0.5 against 0.9
  PeptideIdentificationList low;
  low.push_back(spectrum({hit("THQPSASLDIK", 0.5, {evidence("P_VAR_N39S", 32, 43)})}));
  low.push_back(spectrum({hit(longer, 0.9, {evidence(null_of_second, 32, 43)})}));
  for (PeptideIdentification& id : low) { id.setHigherScoreBetter(false); }
  q = fresh(low);
  TEST_REAL_SIMILAR(q[1], 0.05)
  // target or decoy without the null: a peptide of a decoy protein and of a (target) null, and the other way round
  PeptideHit decoy = hit("LEDASWGK", 6.0, {PeptideEvidence("DECOY_P", 70, 77, 'K', 'R'), evidence(null_of_first, 70, 78)});
  decoy.setMetaValue("target_decoy", "target+decoy");
  PeptideHit target = hit("LEDASWGK", 6.0, {PeptideEvidence("P", 70, 77, 'K', 'R'), evidence("DECOY_" + null_of_first, 70, 78)});
  target.setMetaValue("target_decoy", "target+decoy");
  PeptideHit both_kinds = hit("LEDASWGK", 6.0, {PeptideEvidence("P", 70, 77, 'K', 'R'), evidence("DECOY_" + variant, 70, 78)});
  both_kinds.setMetaValue("target_decoy", "target+decoy");
  PeptideIdentificationList kinds;
  for (const PeptideHit& h : {decoy, target, both_kinds}) { kinds.push_back(spectrum({h})); }
  peff.mapToParents(proteins, kinds);
  ABORT_IF(kinds.size() != 3)
  TEST_STRING_EQUAL(kinds[0].getHits()[0].getMetaValue("target_decoy").toString(), "decoy")
  TEST_STRING_EQUAL(kinds[1].getHits()[0].getMetaValue("target_decoy").toString(), "target")
  TEST_STRING_EQUAL(kinds[2].getHits()[0].getMetaValue("target_decoy").toString(), "target+decoy")
}
END_SECTION

START_SECTION(([EXTRA] mapToParents(): a variant whose mass shift a variable modification makes up for))
{
  // MPNASTICYWDLK, 15-27: S19A is -15.9949, the oxidation of M +15.9949, N17G -57.0215, the carbamidomethylation of C +57.0215
  ProSEPEFF::Settings s = settings(20);
  s.fixed_modifications = {"Carbamidomethyl (C)"};
  s.variable_modifications = {"Oxidation (M)"};
  const auto q_value = [&s](const string& variant, const string& peptide)
  {
    vector<FASTAFile::FASTAEntry> db = {entry("P", "(19|A)(17|G)", P01)};
    ProSEPEFF peff;
    peff.addVariantWindows(db, s);
    const Int start = 14 - static_cast<Int>(peff.find("P_VAR_" + variant)->shift);
    PeptideIdentificationList ids;
    ids.push_back(spectrum({hit(peptide, 9.0, {PeptideEvidence("P_VAR_" + variant, start, start + 12, 'R', 'E')})}));
    vector<ProteinIdentification> none;
    peff.mapToParents(none, ids);
    TEST_STRING_EQUAL(ids[0].getHits()[0].getMetaValue(ProSEPEFF::variantMetaValue()).toString(), "P:" + variant) // (a PSM anyway)
    return peff.getLocusQValues()[variant == "S19A" ? 0 : 1];
  };
  TEST_REAL_SIMILAR(q_value("S19A", "M(Oxidation)PNAATIC(Carbamidomethyl)YWDLK"), -1.0) // the composition of the reference
  TEST_REAL_SIMILAR(q_value("S19A", "MPNAATIC(Carbamidomethyl)YWDLK"), 0.05)
  TEST_REAL_SIMILAR(q_value("N17G", "M(Oxidation)PGASTIC(Carbamidomethyl)YWDLK"), 0.05)
  TEST_REAL_SIMILAR(q_value("N17G", "MPGASTIC(Carbamidomethyl)YWDLK"), 0.05) // (a fixed modification: the reference has it, too)

  // two oxidized M: the composition of the reference peptide with one of them
  {
    const auto q_two = [&s](const string& residue, const string& peptide)
    {
      return qValue({entry("P", "(11|" + residue + ")", "GGELLRMPNASTICYWMLKEGLLDAVAR")}, s, [&](const ProSEPEFF& peff, const vector<FASTAFile::FASTAEntry>&)
      {
        PeptideIdentificationList ids;
        ids.push_back(spectrum({hit(peptide, 9.0, {on(peff, "P_VAR_S11" + residue, 6, 13)})}));
        return ids;
      });
    };
    TEST_REAL_SIMILAR(q_two("A", "M(Oxidation)PNAATIC(Carbamidomethyl)YWM(Oxidation)LK"), -1.0)
    TEST_REAL_SIMILAR(q_two("A", "MPNAATIC(Carbamidomethyl)YWMLK"), 0.05)
    TEST_REAL_SIMILAR(q_two("T", "M(Oxidation)PNATTIC(Carbamidomethyl)YWM(Oxidation)LK"), 0.05)
  }
  // nearly the composition of the reference: D25V with an oxidized M, Q64K unless the peptide ends at the K
  TEST_REAL_SIMILAR(qValue("D25V", s, "M(Oxidation)PNASTIC(Carbamidomethyl)YWVLK", 14), -1.0)
  TEST_REAL_SIMILAR(qValue("D25V", s, "MPNASTIC(Carbamidomethyl)YWVLK", 14), 0.05)
  TEST_REAL_SIMILAR(qValue("Q64K", s, "HASGDFLKPIVEKNC(Carbamidomethyl)TMYR", 51), -1.0)
  TEST_REAL_SIMILAR(qValue("Q64K", s, "HASGDFLKPIVEK", 51), 0.05)
  // modifications of the termini
  s.variable_modifications = {"Acetyl (N-term)", "Methyl (C-term)"};
  TEST_REAL_SIMILAR(qValue("E92S", s, "SWDAVLKPH", 91), 0.05)
  TEST_REAL_SIMILAR(qValue("E92S", s, ".(Acetyl)SWDAVLKPH", 91), -1.0) // E = S + acetyl
  TEST_REAL_SIMILAR(qValue("E76D", s, "GWSADDLK", 70), 0.05)
  TEST_REAL_SIMILAR(qValue("E76D", s, "GWSADDLK.(Methyl)", 70), -1.0)
  // likewise for a null: S73A with an oxidized W (with as many nulls as it takes to draw it)
  s.variable_modifications = {"Oxidation (W)"};
  bool drawn = false;
  for (; !drawn && s.nulls < 100; ++s.nulls)
  {
    const double q = qValue({entry("P", "(71|A)", P01)}, s, [&](const ProSEPEFF& peff, const vector<FASTAFile::FASTAEntry>& db)
    {
      PeptideIdentificationList ids;
      for (const FASTAFile::FASTAEntry& e : db)
      {
        const ProSEPEFF::Window* w = peff.find(e.identifier);
        if (w == nullptr || !w->null || w->variant != "S73A") { continue; }
        drawn = true;
        ids.push_back(spectrum({hit("GW(Oxidation)AADELK", 9.0, {on(peff, e.identifier, 70, 8)})}));
      }
      return ids;
    });
    TEST_REAL_SIMILAR(q, -1.0)
  }
  TEST_EQUAL(drawn, true)
}
END_SECTION

START_SECTION(([EXTRA] mapToParents(): the hits that count for the score of a locus))
{
  // the best spectrum of a run, against a null at 5.0
  const auto q = [](const vector<double>& scores)
  {
    return qValue({entry("P", "(71|A)", P01)}, settings(20), [&](const ProSEPEFF& peff, const vector<FASTAFile::FASTAEntry>& db)
    {
      string null;
      for (const FASTAFile::FASTAEntry& e : db) { if (peff.find(e.identifier) != nullptr && peff.find(e.identifier)->null) { null = e.identifier; } }
      PeptideIdentificationList ids;
      ids.push_back(spectrum({hit(sequenceOf(db, null).substr(70 - peff.find(null)->shift, 8), 5.0, {on(peff, null, 70, 8)})}));
      for (const double score : scores) { ids.push_back(spectrum({hit("AWSADELK", score, {on(peff, "P_VAR_G71A", 70, 8)})})); }
      return ids;
    });
  };
  TEST_REAL_SIMILAR(q({6.0, 3.0}), 0.05)
  TEST_REAL_SIMILAR(q({3.0, 6.0}), 0.05)
  TEST_REAL_SIMILAR(q({3.0, 4.0}), 1.0)
  // not the second hit of a spectrum
  TEST_REAL_SIMILAR(qValue({entry("P", "(71|A)", P01)}, settings(20), [](const ProSEPEFF& peff, const vector<FASTAFile::FASTAEntry>&)
  {
    PeptideIdentificationList ids;
    ids.push_back(spectrum({hit("EGFVR", 9.0, {PeptideEvidence("P", 27, 31, 'K', 'T')}), hit("AWSADELK", 8.0, {on(peff, "P_VAR_G71A", 70, 8)})}));
    return ids;
  }), -1.0)
  // a peptide that ends with the variant residue, not one that ends before it
  TEST_REAL_SIMILAR(qValue("R70K", settings(20), "HASGDFLKPIVEQNCTMYK", 51), 0.05)
  TEST_REAL_SIMILAR(qValue("R70K", settings(20), "HASGDFLKPIVEQNCTMY", 51), -1.0)
}
END_SECTION

START_SECTION(std::shared_ptr<const FragmentIndex::ExcludedPeptides> excludedPeptides() const)
{
  // THQPSANLDIK (33-43) with S37A; the peptides that are not searched for the windows because protein Q has them with I and L
  // exchanged
  const string variant_peptide = "THQPAANLDIK";
  const auto exchanged = [](string s)
  {
    for (char& c : s) { c = c == 'I' ? 'L' : c == 'L' ? 'I' : c; }
    return s;
  };
  const auto excluded = [&](const string& other, const ProSEPEFF::Settings& s)
  {
    vector<FASTAFile::FASTAEntry> db{entry("P", "(37|A)", P01), entry("Q", "", other)};
    ProSEPEFF peff;
    peff.addVariantWindows(db, s);
    const auto peptides = peff.excludedPeptides();
    return ListUtils::concatenate(vector<string>(peptides->begin(), peptides->end()), ",");
  };
  ProSEPEFF::Settings s = settings(20);
  TEST_STRING_EQUAL(exchanged(variant_peptide), "THQPAANIDLK")
  TEST_STRING_EQUAL(excluded("MGGKTHQPAANIDLKGGR", s), variant_peptide)
  TEST_STRING_EQUAL(excluded("MGGKTHQPSANIDLKGGR", s), "") // (the reference peptide, not that of the variant)
  TEST_STRING_EQUAL(excluded("MGGKTHQPAANIDLKGGRTHQPAANLDIK", s), "") // also with the same sequence: found for both
  // only if it is a peptide of the search: cleavage sites, an initial M cut off
  TEST_STRING_EQUAL(excluded("MGGATHQPAANIDLKGGR", s), "")
  TEST_STRING_EQUAL(excluded("MTHQPAANIDLKGGR", s), variant_peptide)
  s.clip_nterm_methionine = false;
  TEST_STRING_EQUAL(excluded("MTHQPAANIDLKGGR", s), "")
  s = settings(20);
  s.full_specificity = false;
  TEST_EQUAL(ListUtils::contains(ListUtils::create<string>(excluded("MGGATHQPAANIDLKGGR", s)), variant_peptide), true)
  TEST_EQUAL(ListUtils::contains(ListUtils::create<string>(excluded("MGGATHQPAANIDLAGGR", s)), variant_peptide), false)
  s = settings(0);
  s.segment_decoys = false; // non-specific
  TEST_STRING_EQUAL(excluded("MGGKTHQPAANIDLKGGR", s), "")

  // a variant without a peptide of its own is not tested (without missed cleavages; with one, its longer peptides are)
  const auto fdr = [&](const string& other, const Size missed_cleavages)
  {
    ProSEPEFF::Settings t = settings(20);
    t.missed_cleavages = missed_cleavages;
    vector<FASTAFile::FASTAEntry> entries{entry("P", "(37|A)", P01), entry("Q", "", other)};
    ProSEPEFF peff;
    peff.addVariantWindows(entries, t);
    return make_pair(peff.getLoci()[0].testable, peff.getLoci()[0].nulls);
  };
  TEST_EQUAL(fdr("MGGKTHQPAANIDLKGGR", 0) == make_pair(false, Size(0)), true)
  TEST_EQUAL(fdr("MGGK" + variant_peptide + "GGR", 0) == make_pair(false, Size(0)), true)
  TEST_EQUAL(fdr("MGGKGGR", 0) == make_pair(true, Size(20)), true)
  TEST_EQUAL(fdr("MGGKTHQPAANIDLKGGR", 1) == make_pair(true, Size(20)), true)
  // also if its segment has too few nulls (A12V; A13G has a peptide of its own); and only peptides in the length range count
  // (E4A: MSDAVGK or, without the initial M, SDAVGK)
  const auto testable = [](vector<FASTAFile::FASTAEntry> entries, const Size nulls, const Size min_length = 7, const Size max_length = 40)
  {
    ProSEPEFF::Settings t = settings(nulls);
    t.missed_cleavages = 0;
    t.peptide_min_length = min_length;
    t.peptide_max_length = max_length;
    ProSEPEFF peff;
    peff.addVariantWindows(entries, t);
    string out;
    for (const ProSEPEFF::Locus& locus : peff.getLoci()) { out += locus.testable ? (locus.nulls > 0 ? "t" : "f") : "-"; }
    return out; // per locus: tested, too few nulls, not testable
  };
  TEST_STRING_EQUAL(testable({entry("P", "(12|V)(13|G)", "MKAAAAAAAAAAAAAK" + P01), entry("Q", "", "MGGKAAAAAAAAAVAAAKGGR")}, 10), "-f")
  TEST_STRING_EQUAL(testable({entry("P", "(4|A)", "MSDEVGKAAR" + P01), entry("Q", "", "MGGKMSDAVGKGGR")}, 20), "-")
  TEST_STRING_EQUAL(testable({entry("P", "(4|A)", "MSDEVGKAAR" + P01), entry("Q", "", "MGGKSDAVGKGGR")}, 20, 6, 6), "-")
  TEST_STRING_EQUAL(testable({entry("P", "(4|A)", "MSDEVGKAAR" + P01), entry("Q", "", "MGGKGGR")}, 20), "t")

  // Complete searches of the spectrum of Q: its peptide, on Q, and no evidence of the variant. The same if a null has the peptide
  // (with one hit per spectrum, the hit would be removed), and in chunks. (MPNASTICYWDLK (15-27) with A18G: of two peptides with
  // the same score, the hit is the first in the alphabet, that with I before L.)
  vector<FASTAFile::FASTAEntry> db{entry("P", "(18|G)", P01)};
  ProSEPEFF windows;
  windows.addVariantWindows(db, settings(20));
  string null_peptide;
  for (const FASTAFile::FASTAEntry& e : db)
  {
    const ProSEPEFF::Window* w = windows.find(e.identifier);
    if (w == nullptr || !w->null) { continue; }
    const string peptide = e.sequence.substr(14 - w->shift, 13);
    if (peptide < exchanged(peptide)) { null_peptide = peptide; }
  }
  ABORT_IF(null_peptide.size() != 13)
  for (const string& peptide : {exchanged("MPNGSTICYWDLK"), exchanged(null_peptide)})
  {
    for (const int chunk_size : {0, 1})
    {
      PeakMap spectra;
      spectra.addSpectrum(makeSpectrum(AASequence::fromString(peptide), 0));
      ProSEAlgorithm algorithm;
      Param extra;
      extra.setValue("database:peff_variants", "simple");
      extra.setValue("database:peff_nulls", 20);
      extra.setValue("database:chunk_size", chunk_size);
      extra.setValue("report:top_hits", 1);
      algorithm.setParameters(searchParameters(extra));
      vector<ProteinIdentification> proteins;
      PeptideIdentificationList ids;
      TEST_EQUAL(algorithm.search(spectra, {entry("P", "(18|G)", P01), entry("Q", "", "MGGK" + peptide + "GGR")}, proteins, ids)
                 == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
      ABORT_IF(algorithm.getVariantWindows() == nullptr)
      TEST_EQUAL(ids.size(), 1)
      ABORT_IF(ids.size() != 1)
      const PeptideHit& best = ids[0].getHits()[0];
      TEST_STRING_EQUAL(best.getSequence().toString(), peptide)
      TEST_EQUAL(best.metaValueExists(ProSEPEFF::variantMetaValue()), false)
      TEST_EQUAL(best.getPeptideEvidences().size(), 1)
      TEST_STRING_EQUAL(best.getPeptideEvidences()[0].getProteinAccession(), "Q")
      TEST_EQUAL(candidates(*algorithm.getVariantWindows(), 0.05).size(), 0)
    }
  }
}
END_SECTION

START_SECTION(([EXTRA] storeVariantStatus(): q-value, fragment ions next to the variant, variants of the same mass))
{
  // G71A and S73T of GWSADELK have the same mass; T85A; H79S: not found; L77I: not searched
  vector<FASTAFile::FASTAEntry> db = {entry("P", "(71|A)(73|T)(85|A)(79|S)(77|I)(57|*)", P01)};
  ProSEPEFF peff;
  TEST_EQUAL(peff.addVariantWindows(db, settings(20)), 5)
  const auto variant_hit = [&](const string& name, const string& sequence, Size begin, const vector<string>& ions)
  {
    const Int start = static_cast<Int>(begin - peff.find(name)->shift);
    PeptideHit h = hit(sequence, 8.0, {PeptideEvidence(name, start, start + static_cast<Int>(sequence.size()) - 1, 'R', 'H')});
    vector<PeptideHit::PeakAnnotation> peaks;
    for (const string& ion : ions)
    {
      PeptideHit::PeakAnnotation peak;
      peak.annotation = ion;
      peak.charge = 1;
      peak.mz = 100.0;
      peak.intensity = 1.0;
      peaks.push_back(peak);
    }
    h.setPeakAnnotations(peaks);
    return h;
  };
  const auto table = [&](const vector<string>& ions)
  {
    PeptideIdentificationList ids;
    ids.push_back(spectrum({variant_hit("P_VAR_G71A", "AWSADELK", 70, ions)}));
    ids.push_back(spectrum({variant_hit("P_VAR_T85A", "HPFNQGAICMSYR", 78, {"b6+", "y6-H2O1+", "[M+H]+"})}));
    vector<ProteinIdentification> no_proteins;
    peff.mapToParents(no_proteins, ids);
    string filename;
    NEW_TMP_FILE(filename)
    peff.storeVariantStatus(filename, {&ids}, 0.01);
    map<string, map<string, string>> rows; // variant -> column -> value
    ifstream in(filename);
    string line;
    vector<string> header, values;
    getline(in, line);
    StringUtils::split(line, '\t', header);
    while (getline(in, line))
    {
      StringUtils::split(line, '\t', values);
      TEST_EQUAL(values.size(), header.size())
      for (Size k = 0; k < min(values.size(), header.size()); ++k) { rows[values[2]][header[k]] = values[k]; }
    }
    return rows;
  };
  // y6 and b2: the bond after S73 (b3, y5) is not seen, the one before it (b2, y6) is; b1/y7 (after A71) is not
  auto rows = table({"y6+", "b2+", "y3++"});
  TEST_EQUAL(rows.size(), 6)
  TEST_STRING_EQUAL(rows["G71A"]["locus"], "GWSADELK+14.0157")
  TEST_STRING_EQUAL(rows["G71A"]["variant_fdr"], "tested")
  TEST_REAL_SIMILAR(StringUtils::toDouble(rows["G71A"]["variant_q"]), 1.0 / 40) // two loci won
  TEST_STRING_EQUAL(rows["S73T"]["variant_q"], rows["G71A"]["variant_q"])        // the q-value is that of the locus
  TEST_STRING_EQUAL(rows["G71A"]["psms"], "1")
  TEST_STRING_EQUAL(rows["S73T"]["psms"], "0")
  TEST_STRING_EQUAL(rows["G71A"]["flanking_ions"], "0") // b1/y7 only: no peptide bond before the first residue
  TEST_STRING_EQUAL(rows["G71A"]["not_separated_from"], "") // b2/y6 is between them
  TEST_STRING_EQUAL(rows["T85A"]["flanking_ions"], "2")     // b6 before it, y6 after it
  TEST_STRING_EQUAL(rows["T85A"]["locus"], "HPFNQGTICMSYR-30.0106")
  TEST_STRING_EQUAL(rows["H79S"]["variant_fdr"], "tested")
  TEST_STRING_EQUAL(rows["H79S"]["variant_q"], "")
  TEST_STRING_EQUAL(rows["H79S"]["flanking_ions"], "")
  TEST_STRING_EQUAL(rows["L77I"]["variant_fdr"], "")
  TEST_STRING_EQUAL(rows["L77I"]["reason"], "isobaric_to_reference")
  TEST_STRING_EQUAL(rows["F57*"]["variant_fdr"], "stop_gain")
  TEST_STRING_EQUAL(rows["F57*"]["locus"], "")
  // S + 14.0157 = methylation of S; the substitution itself, which UniMod lists as well, is not named
  TEST_EQUAL(rows["S73T"]["similar_modifications"].find("Methyl (S)") != string::npos, true)
  TEST_EQUAL(rows["S73T"]["similar_modifications"].find("->") == string::npos, true)
  // no ion between A71 and S73
  rows = table({"y3+", "b5+"});
  TEST_STRING_EQUAL(rows["G71A"]["not_separated_from"], "S73T")
  rows = table({"b1+"});
  TEST_STRING_EQUAL(rows["G71A"]["not_separated_from"], "")
  TEST_STRING_EQUAL(rows["G71A"]["flanking_ions"], "1")
  // without fragment annotations: nothing known
  rows = table({});
  TEST_STRING_EQUAL(rows["G71A"]["not_separated_from"], "")
  TEST_STRING_EQUAL(rows["G71A"]["flanking_ions"], "")

  // several PSMs with q-values of a variant, and a locus that a null wins
  vector<FASTAFile::FASTAEntry> db2 = {entry("P", "(71|A)(73|T)(85|A)(79|S)", P01)};
  ProSEPEFF second;
  second.addVariantWindows(db2, settings(20));
  string null_of_h79, null_peptide;
  for (const FASTAFile::FASTAEntry& e : db2)
  {
    const ProSEPEFF::Window* w = second.find(e.identifier);
    if (w == nullptr || !w->null || w->locus != 2) { continue; }
    null_of_h79 = e.identifier;
    null_peptide = e.sequence.substr(78 - w->shift, 13);
  }
  ABORT_IF(null_of_h79.empty())
  PeptideIdentificationList ids;
  const auto add = [&](const string& name, const string& sequence, Size begin, const vector<string>& ions, double q)
  {
    PeptideHit h = variant_hit("P_VAR_G71A", sequence, begin, ions); // (the peaks)
    const Int start = static_cast<Int>(begin - second.find(name)->shift);
    h.setPeptideEvidences({PeptideEvidence(name, start, start + static_cast<Int>(sequence.size()) - 1, 'R', 'H')});
    h.setScore(q);
    PeptideIdentification id = spectrum({h});
    id.setScoreType("q-value");
    id.setHigherScoreBetter(false);
    ids.push_back(id);
  };
  add("P_VAR_T85A", "HPFNQGAICMSYR", 78, {"b6+"}, 0.001);
  add("P_VAR_T85A", "HPFNQGAICMSYR", 78, {}, 0.002);
  add("P_VAR_T85A", "HPFNQGAICMSYR", 78, {"b6+", "y6+"}, 0.5); // above the threshold
  add("P_VAR_H79S", "SPFNQGTICMSYR", 78, {}, 0.001);
  add(null_of_h79, null_peptide, 78, {}, 0.0001);
  add("P_VAR_G71A", "AWSADELK", 70, {"b1+"}, 0.001);
  vector<ProteinIdentification> no_proteins;
  second.mapToParents(no_proteins, ids);
  const vector<ProSEPEFF::VariantCounts> counts = second.countPSMs({&ids}, 0.01);
  ABORT_IF(counts.size() != 4)
  TEST_EQUAL(counts[2].psms, 3)
  TEST_EQUAL(counts[2].passing_psms, 2)
  TEST_EQUAL(counts[2].annotated, true)
  TEST_EQUAL(counts[2].flanking_ions, 1)
  TEST_REAL_SIMILAR(counts[2].best_q, 0.001)
  TEST_EQUAL(counts[3].annotated, false)
  const vector<double> q = second.getLocusQValues();
  TEST_REAL_SIMILAR(q[second.getVariantStatus()[3].locus], 1.0) // H79S: beaten
  TEST_EQUAL(q[second.getVariantStatus()[2].locus] < 0.1, true)
}
END_SECTION

START_SECTION(([EXTRA] countPSMs(): variants of a locus that no ion separates, ions next to the variant))
{
  // G12D and G13D: no ion between them
  auto c = countsOf({entry("RAS", "(12|D)(13|D)", "MTEYKLVVVGAGGVGKSALTIQLIQNHFVDEYDPTIEDSYRK")}, settings(),
                    {{"RAS_VAR_G12D", "LVVVGADGVGK", 5, {"b6+", "y3+"}}});
  TEST_EQUAL(c[0].not_separated == vector<Size>({1}), true)
  // G55A, D56E and V62L have the same mass; HASADFLKP does not hold V62, FLKPLVEQNCTMYR neither G55 nor D56
  const vector<FASTAFile::FASTAEntry> three = {entry("P", "(55|A)(56|E)(62|L)", P01)};
  c = countsOf(three, settings(), {{"P_VAR_G55A", "HASADFLKP", 51, {"b2+"}}});
  TEST_EQUAL(c[0].not_separated == vector<Size>({1}), true)
  c = countsOf(three, settings(), {{"P_VAR_V62L", "FLKPLVEQNCTMYR", 56, {"y3+"}}});
  TEST_EQUAL(c[2].not_separated.empty(), true)

  // the bonds next to T85A: those of the best PSM, ions of all series
  const auto flanking = [](const vector<vector<string>>& psms)
  {
    vector<tuple<string, string, Size, vector<string>>> hits;
    for (const vector<string>& ions : psms) { hits.emplace_back("P_VAR_T85A", "HPFNQGAICMSYR", 78, ions); }
    return countsOf({entry("P", "(85|A)", P01)}, settings(), hits)[0].flanking_ions;
  };
  TEST_EQUAL(flanking({{"b6+", "y6+"}, {"b6+"}}), 2)
  TEST_EQUAL(flanking({{"b6+"}, {"y7+"}}), 1)
  TEST_EQUAL(flanking({{"c6+", "z6+"}}), 2)
  TEST_EQUAL(flanking({{"c6+", "z.6+"}}), 2)
  TEST_EQUAL(flanking({{"c6+", "z'6+"}}), 2)
  TEST_EQUAL(flanking({{"a6+", "x6+"}}), 2)
  // a non-specific search has no loci
  ProSEPEFF::Settings s = settings();
  s.segment_decoys = false;
  s.full_specificity = false;
  c = countsOf({entry("P", "(39|S)", P01)}, s, {{"P_VAR_N39S", "QPSASLDIK", 34, {"b4+", "y4+"}}});
  TEST_EQUAL(c[0].flanking_ions, 2)
  TEST_EQUAL(c[0].not_separated.empty(), true)
}
END_SECTION

START_SECTION(([EXTRA] storeVariantStatus(): modifications that look like the variant))
{
  string filename;
  NEW_TMP_FILE(filename)
  ProSEPEFF::Settings s = settings();
  s.fixed_modifications = {"Carbamidomethyl (C)"};
  const auto similar = [&](const string& annotation, const string& sequence, const string& variant)
  {
    return tableOf({entry("P", annotation, sequence)}, s, filename)[variant]["similar_modifications"];
  };
  // N39C with the fixed modification: +45.9877, methylthiolation of N
  TEST_EQUAL(similar("(39|C)", P01, "N39C").find("Methylthio (N)") != string::npos, true)
  // L -> P after an N-terminal Q or C: the loss of NH3 there, one 13C peak on; not after another residue, nor L -> V
  TEST_EQUAL(similar("(5|P)", "MKQALDEAVGHSK", "L5P").find("Gln->pyro-Glu (N-term Q)") != string::npos, true)
  TEST_EQUAL(similar("(5|P)", "MKCALDEAVGHSK", "L5P").find("Ammonia-loss (N-term C)") != string::npos, true)
  TEST_EQUAL(similar("(5|P)", "MKEALDEAVGHSK", "L5P").find("N-term") == string::npos, true)
  TEST_EQUAL(similar("(5|V)", "MKQALDEAVGHSK", "L5V").find("N-term") == string::npos, true)
}
END_SECTION

START_SECTION(([EXTRA] countPSMs(): I and L at one position, storeVariantStatus(): modifications of a residue with a fixed one))
{
  // V8I and V8L are one peptide for a spectrum. C22D: a modification of the C that looks like it takes the place of the fixed one
  vector<FASTAFile::FASTAEntry> db = {entry("P", "(8|I)(8|L)(22|D)", P01), entry("Q", "(8|I)", P01)};
  ProSEPEFF::Settings s = settings(20);
  s.fixed_modifications = {"Carbamidomethyl (C)"};
  ProSEPEFF peff;
  peff.addVariantWindows(db, s);
  PeptideHit h = hit("ILGFHQR", 9.0, {});
  vector<PeptideEvidence> evidences;
  for (const string& name : {string("P_VAR_V8I"), string("Q_VAR_V8I")})
  {
    const Int start = 7 - static_cast<Int>(peff.find(name)->shift);
    evidences.emplace_back(name, start, start + 6, 'K', 'M');
  }
  h.setPeptideEvidences(evidences);
  vector<PeptideHit::PeakAnnotation> peaks(2);
  peaks[0].annotation = "b1+";
  peaks[1].annotation = "y6+";
  h.setPeakAnnotations(peaks);
  PeptideIdentificationList ids;
  ids.push_back(spectrum({h}));
  vector<ProteinIdentification> none;
  peff.mapToParents(none, ids);
  const vector<ProSEPEFF::VariantCounts> counts = peff.countPSMs({&ids}, 0.01);
  ABORT_IF(counts.size() != 4)
  TEST_EQUAL(peff.getLoci()[0].variants.size(), 3)
  TEST_EQUAL(counts[0].not_separated == vector<Size>({1}), true) // V8L, not V8I of Q
  TEST_EQUAL(counts[3].not_separated == vector<Size>({1}), true)
  string filename;
  NEW_TMP_FILE(filename)
  peff.storeVariantStatus(filename, {&ids}, 0.01);
  ifstream in(filename);
  string line;
  for (Size k = 0; k < 4; ++k) { getline(in, line); }
  STATUS(line)
  TEST_EQUAL(line.find("C22D") != string::npos, true)
  TEST_EQUAL(line.find("MPNASTICYWDLK-44.9") != string::npos || line.find("MPNASTICYWDLK-45.0") != string::npos, true) // the locus: with the fixed modification
  TEST_EQUAL(line.find("Thiazolidine (C)") != string::npos, true) // +12.0000 instead of the fixed one; C22D is +12.0181
}
END_SECTION

START_SECTION(([EXTRA] complete searches: the variants in the sample are candidates, the others hardly ever, no null is reported))
{
  TEST_EQUAL(data().present.size(), 8)
  TEST_EQUAL(data().absent.size() > 40, true)
  Param with_nulls;
  with_nulls.setValue("database:peff_variants", "simple");
  with_nulls.setValue("database:peff_nulls", 20);
  // the ways to search: mapping by PeptideIndexing, the database in chunks, paired decoys, semi-specific, rescoring,
  // no decoys, one chunk
  vector<Param> configurations(8, with_nulls);
  configurations[1].setValue("peptide:protein_mapping", "PeptideIndexing");
  configurations[2].setValue("database:chunk_size", 200);
  configurations[3].setValue("decoy_method", "keep_termini");
  configurations[4].setValue("peptide:enzyme_specificity", "semi");
  configurations[5].setValue("rescore", "true");
  configurations[6].setValue("decoys", "ignore");
  configurations[7].setValue("database:chunk_size", 1000000);
  for (Size k = 0; k < configurations.size(); ++k)
  {
    STATUS("configuration " << k)
    const Result r = search(data().annotated, configurations[k]);
    TEST_EQUAL(r.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    ABORT_IF(r.peff == nullptr)
    // (at a q-value of 0.05 with 8 present variants, one of the 52 absent ones is a candidate now and then)
    const set<string> found = candidates(*r.peff, 0.05);
    TEST_EQUAL(includes(found.begin(), found.end(), data().present.begin(), data().present.end()), true)
    TEST_EQUAL(found.size() <= data().present.size() + 2, true)
    TEST_EQUAL(namesWindow(r), false)
    Size nulls = 0;
    for (const ProSEPEFF::Locus& locus : r.peff->getLoci()) { nulls += locus.nulls; }
    TEST_EQUAL(nulls, 20 * (data().present.size() + data().absent.size()))
    // modified peptides are taken for variants that are not in the sample: they have PSMs, but no small q-value
    set<string> with_psms;
    const vector<ProSEPEFF::VariantCounts> counts = r.peff->countPSMs({&r.peptides}, 1.0);
    for (Size n = 0; n < counts.size(); ++n)
    {
      if (counts[n].psms > 0) { with_psms.insert(r.peff->getVariantStatus()[n].protein + ":" + r.peff->getVariantStatus()[n].variant); }
    }
    if (k == 0) { TEST_EQUAL(with_psms.size() > data().present.size(), true) }
    TEST_EQUAL(includes(with_psms.begin(), with_psms.end(), data().present.begin(), data().present.end()), true)
  }
}
END_SECTION

START_SECTION(([EXTRA] nulls and variants leave the other results as they are))
{
  Param none, variants, nulls;
  variants.setValue("database:peff_variants", "simple");
  nulls = variants;
  nulls.setValue("database:peff_nulls", 20);
  // without the option: the annotated database is searched like the FASTA file
  const Result fasta = search(data().proteins, none), off = search(data().annotated, none);
  TEST_EQUAL(bestHits(fasta) == bestHits(off), true)
  TEST_EQUAL(off.peff == nullptr, true)
  // the spectra of peptides of the proteins keep their hit and score, with variants and with nulls
  const Result with_variants = search(data().annotated, variants), with_nulls = search(data().annotated, nulls);
  const map<string, string> expected = bestHits(fasta), found_variants = bestHits(with_variants), found_nulls = bestHits(with_nulls);
  Size compared = 0;
  for (const auto& [reference, hit_and_score] : expected)
  {
    if (data().reference_peptides.count(hit_and_score.substr(0, hit_and_score.find(' '))) == 0) { continue; }
    ++compared;
    TEST_STRING_EQUAL(found_variants.count(reference) ? found_variants.at(reference) : "", hit_and_score)
    TEST_STRING_EQUAL(found_nulls.count(reference) ? found_nulls.at(reference) : "", hit_and_score)
  }
  TEST_EQUAL(compared >= data().reference_peptides.size(), true)
}
END_SECTION

START_SECTION(([EXTRA] complete search: another protein with X at the position of a variant))
{
  // it does not hold the peptide of the variant (or of a null)
  vector<FASTAFile::FASTAEntry> db = data().annotated;
  Size n = 0;
  for (const string& name : data().present)
  {
    const Size colon = name.rfind(':');
    const string protein = name.substr(0, colon);
    string sequence = sequenceOf(data().proteins, protein);
    sequence[StringUtils::toInt32(name.substr(colon + 2, name.size() - colon - 3)) - 1] = 'X';
    db.push_back({"X" + StringUtils::toStr(++n), "", sequence});
  }
  Param extra;
  extra.setValue("database:peff_variants", "simple");
  extra.setValue("database:peff_nulls", 20);
  for (const int chunk_size : {0, 200})
  {
    extra.setValue("database:chunk_size", chunk_size);
    const Result r = search(db, extra);
    ABORT_IF(r.peff == nullptr)
    const set<string> found = candidates(*r.peff, 0.05);
    TEST_EQUAL(includes(found.begin(), found.end(), data().present.begin(), data().present.end()), true)
    Size of_variants = 0;
    for (const ProSEPEFF::VariantCounts& c : r.peff->countPSMs({&r.peptides}, 1.0)) { of_variants += c.psms > 0; }
    TEST_EQUAL(of_variants >= data().present.size(), true)
  }
}
END_SECTION

START_SECTION(([EXTRA] the calibration of a search in chunks samples proteins, not the windows of variants))
{
  struct Algorithm : ProSEAlgorithm { using ProSEAlgorithm::buildCalibrationSample_; };
  Param extra;
  extra.setValue("database:peff_variants", "simple");
  extra.setValue("database:peff_nulls", 20);
  extra.setValue("database:chunk_size", 12);
  Algorithm algorithm;
  algorithm.setParameters(searchParameters(extra));
  const ProSEAlgorithm::SearchContext context = algorithm.prepareContext(data().annotated);
  TEST_EQUAL(context.db.size() > 2000, true)
  const vector<FASTAFile::FASTAEntry> sample = algorithm.buildCalibrationSample_(context.db);
  TEST_EQUAL(sample.size(), 12)
  Size decoys = 0;
  for (const FASTAFile::FASTAEntry& e : sample)
  {
    TEST_EQUAL(e.identifier.find("_NULL_") == string::npos && e.identifier.find("_VAR_") == string::npos, true)
    decoys += StringUtils::hasPrefix(e.identifier, "DECOY_");
  }
  TEST_EQUAL(decoys > 0 && decoys < 12, true)
}
END_SECTION

START_SECTION(([EXTRA] complete search: the deamidated reference peptide is not reported as N -> D, nor L as I))
{
  const vector<FASTAFile::FASTAEntry> db = {entry("P", "(17|D)(40|I)(39|D)(21|L)", P01)};
  PeakMap spectra;
  spectra.addSpectrum(makeSpectrum(AASequence::fromString("THQPSAN(Deamidated)LDIK"), 0));
  spectra.addSpectrum(makeSpectrum(AASequence::fromString("THQPSANLDIK"), 1));
  spectra.addSpectrum(makeSpectrum(AASequence::fromString("MPNASTICYWDLK"), 2));
  for (const vector<string>& modifications : {vector<string>{}, vector<string>{"Deamidated (N)"}})
  {
    ProSEAlgorithm algorithm;
    Param extra;
    extra.setValue("database:peff_variants", "simple");
    extra.setValue("modifications:variable", modifications);
    algorithm.setParameters(searchParameters(extra));
    vector<ProteinIdentification> proteins;
    PeptideIdentificationList ids;
    PeakMap copy = spectra;
    TEST_EQUAL(algorithm.search(copy, db, proteins, ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    TEST_EQUAL(ids.size() >= 2, true)
    for (const PeptideIdentification& id : ids)
    {
      for (const PeptideHit& h : id.getHits()) { TEST_EQUAL(h.metaValueExists(ProSEPEFF::variantMetaValue()), false) }
    }
    TEST_EQUAL(ids[0].getHits()[0].getSequence().toString() == "THQPSAN(Deamidated)LDIK", !modifications.empty())
  }
}
END_SECTION

START_SECTION(([EXTRA] complete search: variants at the start of the protein))
{
  // S2G in MSDEREK: found with and without the initial M; M1V: the protein then starts with V
  const vector<FASTAFile::FASTAEntry> db = {entry("P", "(2|G)(1|V)", P01)};
  PeakMap spectra;
  spectra.addSpectrum(makeSpectrum(AASequence::fromString("MGDEREK"), 0));
  spectra.addSpectrum(makeSpectrum(AASequence::fromString("VSDEREK"), 1));
  ProSEAlgorithm algorithm;
  Param extra;
  extra.setValue("database:peff_variants", "simple");
  algorithm.setParameters(searchParameters(extra));
  vector<ProteinIdentification> proteins;
  PeptideIdentificationList ids;
  TEST_EQUAL(algorithm.search(spectra, db, proteins, ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
  ABORT_IF(ids.size() != 2)
  TEST_STRING_EQUAL(ids[0].getHits()[0].getSequence().toString(), "MGDEREK")
  TEST_STRING_EQUAL(ids[0].getHits()[0].getMetaValue(ProSEPEFF::variantMetaValue()).toString(), "P:S2G")
  TEST_STRING_EQUAL(ids[1].getHits()[0].getSequence().toString(), "VSDEREK")
  TEST_STRING_EQUAL(ids[1].getHits()[0].getMetaValue(ProSEPEFF::variantMetaValue()).toString(), "P:M1V")
  TEST_EQUAL(ids[1].getHits()[0].getPeptideEvidences()[0].getStart(), 0)
}
END_SECTION

START_SECTION(([EXTRA] complete search: variants in a non-specific search, also with low_memory))
{
  // peptides of 9 residues with S37F and N39S, without an end at a cleavage site; a stop codon has no peptide of its own
  const vector<FASTAFile::FASTAEntry> db = {entry("P", "(37|F)(39|S)(57|*)", P01)};
  for (const string& low_memory : {string("false"), string("true")})
  {
    PeakMap spectra;
    spectra.addSpectrum(makeSpectrum(AASequence::fromString("RTHQPFANL"), 0));
    spectra.addSpectrum(makeSpectrum(AASequence::fromString("QPSASLDIK"), 1));
    spectra.addSpectrum(makeSpectrum(AASequence::fromString("QPSANLDIK"), 2));
    ProSEAlgorithm algorithm;
    Param extra;
    extra.setValue("database:peff_variants", "simple");
    extra.setValue("peptide:enzyme_specificity", "none");
    extra.setValue("peptide:max_size", 12);
    extra.setValue("low_memory", low_memory);
    algorithm.setParameters(searchParameters(extra));
    vector<ProteinIdentification> proteins;
    PeptideIdentificationList ids;
    TEST_EQUAL(algorithm.search(spectra, db, proteins, ids) == ProSEAlgorithm::ExitCodes::EXECUTION_OK, true)
    ABORT_IF(ids.size() != 3)
    TEST_STRING_EQUAL(ids[0].getHits()[0].getSequence().toString(), "RTHQPFANL")
    TEST_STRING_EQUAL(ids[0].getHits()[0].getMetaValue(ProSEPEFF::variantMetaValue()).toString(), "P:S37F")
    TEST_STRING_EQUAL(ids[1].getHits()[0].getSequence().toString(), "QPSASLDIK")
    TEST_STRING_EQUAL(ids[1].getHits()[0].getMetaValue(ProSEPEFF::variantMetaValue()).toString(), "P:N39S")
    TEST_STRING_EQUAL(ids[2].getHits()[0].getSequence().toString(), "QPSANLDIK")
    TEST_EQUAL(ids[2].getHits()[0].metaValueExists(ProSEPEFF::variantMetaValue()), false)
    ABORT_IF(algorithm.getVariantWindows() == nullptr)
    TEST_STRING_EQUAL(algorithm.getVariantWindows()->getVariantStatus()[2].reason, "no_distinguishing_peptide")
  }
}
END_SECTION

START_SECTION(([EXTRA] complete search: the digestion settings decide which variants are searched))
{
  // E6A: MSDERAK and AKVLGFHQR with a missed cleavage; F57*: ERHASGD, if one end may be anywhere, with a missed cleavage
  const vector<FASTAFile::FASTAEntry> db = {entry("P", "(6|A)(57|*)", P01)};
  const auto reasons_of = [&db](const string& specificity, const int missed, const int max_size)
  {
    Param extra;
    extra.setValue("database:peff_variants", "simple");
    extra.setValue("peptide:enzyme_specificity", specificity);
    extra.setValue("peptide:missed_cleavages", missed);
    extra.setValue("peptide:min_size", 7);
    extra.setValue("peptide:max_size", max_size);
    const Result r = search(db, extra);
    return r.peff->getVariantStatus()[0].reason + "," + r.peff->getVariantStatus()[1].reason;
  };
  TEST_STRING_EQUAL(reasons_of("full", 1, 40), ",")
  TEST_STRING_EQUAL(reasons_of("full", 0, 40), "no_distinguishing_peptide,no_distinguishing_peptide")
  TEST_STRING_EQUAL(reasons_of("full", 1, 7), ",no_distinguishing_peptide") // WTERHASGD has 9 residues
  TEST_STRING_EQUAL(reasons_of("semi", 1, 7), ",")
  // ADSGHLK without the initial M
  for (const string& clip : {string("true"), string("false")})
  {
    Param extra;
    extra.setValue("database:peff_variants", "simple");
    extra.setValue("peptide:missed_cleavages", 0);
    extra.setValue("peptide:max_size", 7);
    extra.setValue("peptide:clip_nterm_methionine", clip);
    const Result r = search({entry("P", "(4|S)", "MADEGHLKAAAAAAAAR")}, extra);
    TEST_STRING_EQUAL(r.peff->getVariantStatus()[0].reason, clip == "true" ? "" : "no_distinguishing_peptide")
  }
  // no variants in the database, or none that the targets name
  Param extra;
  extra.setValue("database:peff_variants", "simple");
  TEST_EQUAL(search(data().proteins, extra).peff == nullptr, true)
  extra.setValue("database:peff_targets", vector<string>{"NOSUCH"});
  TEST_EQUAL(search(data().annotated, extra).peff == nullptr, true)
}
END_SECTION

START_SECTION(([EXTRA] searches that the variants do not support are refused))
{
  Param p;
  p.setValue("database:peff_variants", "simple");
  p.setValue("database:peff_nulls", 20);
  // an open search, and no cleavage segments
  Param open = p;
  open.setValue("precursor:mass_tolerance_unit", "Da");
  open.setValue("precursor:mass_tolerance_lower", 100.0);
  open.setValue("precursor:mass_tolerance_upper", 100.0);
  TEST_EXCEPTION(Exception::InvalidParameter, search(data().annotated, open))
  Param unspecific = p;
  unspecific.setValue("enzyme", "unspecific cleavage");
  TEST_EXCEPTION(Exception::InvalidParameter, search(data().annotated, unspecific))
  Param nonspecific = p;
  nonspecific.setValue("peptide:enzyme_specificity", "none");
  TEST_EXCEPTION(Exception::InvalidParameter, search(data().annotated, nonspecific))
  // a motif, which the nulls need not have
  Param motif = p;
  motif.setValue("peptide:motif", "N[^P][ST]");
  TEST_EXCEPTION(Exception::InvalidParameter, search(data().annotated, motif))
  // decoys of the database: none for the variants
  vector<FASTAFile::FASTAEntry> with_decoys = data().annotated;
  for (const FASTAFile::FASTAEntry& e : data().proteins) { with_decoys.push_back({"DECOY_" + e.identifier, "", string(e.sequence.rbegin(), e.sequence.rend())}); }
  Param reuse = p;
  reuse.setValue("decoys", "auto");
  TEST_EXCEPTION(Exception::InvalidParameter, search(with_decoys, reuse))
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
