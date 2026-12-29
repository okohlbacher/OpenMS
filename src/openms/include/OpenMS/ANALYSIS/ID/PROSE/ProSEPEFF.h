// Copyright (c) 2002-present, The OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer:  $
// $Authors:  $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/ANALYSIS/ID/FragmentIndex.h>
#include <OpenMS/CHEMISTRY/EnzymaticDigestion.h>
#include <OpenMS/DATASTRUCTURES/TypeAliases.h>
#include <OpenMS/FORMAT/FASTAFile.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>

#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace OpenMS
{
  /**
   * @brief The sequence variants of a PEFF database as peptides of a ProSE search (database:peff_variants).
   *
   * A PEFF database read as FASTA (FASTAFile skips the PEFF header lines) keeps the annotations of every entry in its
   * description. For each simple variant (\\VariantSimple: one residue substituted by another) addVariantWindows() appends
   * a @em window to the database: a stretch of the protein around the variant, with the variant residue, long enough that
   * every peptide of the search that the variant changes lies inside it, away from its ends. The window is searched like
   * any other entry, so its peptides are digested with the enzyme, specificity and length limits of the search, and the
   * decoys are generated for it as for the proteins.
   *
   * Each window has a @em region: the residues the variant can change (the variant, the residue before and the two after
   * it, which decide whether the enzyme cleaves next to it). FragmentIndex::setPeptideRegions() with peptideRegions() indexes only the
   * peptides of a window that overlap its region. The others are peptides of the protein itself (already indexed for it)
   * or, at the ends of the window, peptides the protein does not have (the window ends are not protein termini). The
   * decoys of the windows get the corresponding regions (addDecoys()).
   *
   * After the hits are mapped to the entries of the database (PeptideIndexing or the fragment index), mapToParents()
   * maps the hits of the windows back to the proteins they come from: the evidences of a window become evidences of its
   * protein (decoy protein), at the protein positions, and the windows leave the protein hits. A hit whose sequence occurs
   * in a window but in no other entry gets the meta value variantMetaValue() with the variants (e.g. "sp:P04637:R175H";
   * for a decoy, those of the decoy windows, e.g. "DECOY_sp:P04637:R175H"), so that the variant hits can be told apart
   * from the others among the decoys as well (e.g. for a target-decoy competition of their own). With windows, no hit of the
   * search is mapped to a protein with an ambiguous residue (B, J, X, Z) in the place of one of the peptide's: a protein
   * with an X at the position of a variant would take its hits.
   *
   * How the windows are cut (see addVariantWindows()):
   * - The window reaches at least peptide:max_size + 1 residues beyond the residues the variant can change (in the
   *   target, and with decoys that keep the residues of a cleavage segment in place, in its decoy). A peptide that overlaps
   *   the region therefore never touches an end of the window. With peptide:max_size 0 (no maximum), or 'no cleavage', the
   *   window is the whole protein.
   * - With decoys built per cleavage segment (decoy_method 'reverse' with a cleaving enzyme and a specific digestion, or
   *   'keep_termini') the window starts and ends at cleavage sites of the protein, and one more segment is added at its
   *   end: its decoy then has the residues of the protein's decoy, at the same positions (DecoyGenerator::reversePeptides()
   *   reverses the last segment of a sequence as a whole). Otherwise (the decoy reverses the whole entry) the decoy of the
   *   window is a stretch of the protein's decoy as well, mirrored.
   * - A window does not start with M, unless it starts the protein: a generated decoy keeps an initial M in place when
   *   peptide:clip_nterm_methionine is set, which would shift it against the protein's decoy.
   *
   * Stop codons (\\VariantSimple to a stop codon, `*`, e.g. `Q13*`): the window is the protein up to the residue before
   * the stop, and ends at a protein C-terminus there (its region: the last residue, i.e. the peptides that end at the new
   * C-terminus).
   *
   * Not searched: a variant to the residue it replaces, to a letter without a residue of known mass (X, B, Z, ...), a stop
   * codon at the first residue, a position outside the protein, \\VariantComplex (insertions, deletions) and
   * combinations of variants; and the variants that no spectrum can tell from the reference: I and L exchanged, a variant
   * that a modification of the reference residue imitates exactly (N -> D and Q -> E: deamidation, always; others if the
   * modification is searched), and one without a peptide of its own in the length range of the search.
   * getVariantStatus() records every annotated variant with whether it is searched and why not; storeVariantStatus()
   * writes it with the PSMs of each variant.
   *
   * <b>Candidates among the variants</b> (Settings::nulls, database:peff_nulls). Few variant PSMs among many PSMs of the
   * proteins: the FDR of all PSMs says nothing about them, a decoy-based FDR of their own has too few decoys, and most
   * false variant PSMs are modified peptides of the same protein region, which reversed decoys do not imitate. Instead,
   * every variant competes with substitutions of the same peptide that nobody annotated, its @em nulls:
   * - A @em locus is what is tested: a cleavage segment of the protein (I = L) with a mass shift. Annotated variants of
   *   one segment with the same mass shift (e.g. G12D and G13D) are one locus, as are those of proteins that share it.
   * - Each locus gets Settings::nulls nulls of its own: substitutions in the same segment, each with another mass shift
   *   (a locus with n variants: up to n substitutions of one mass shift per null), as near to its variants as possible (a
   *   variant at the first residues of a peptide leaves nearly all y ions of the reference peptide as they are, one in the
   *   middle half of them), those at the same distance drawn with a fixed seed. Not drawn: the mass shift of any variant
   *   annotated for the segment, or of a searched modification of the residue; what changes the cleavage sites (in the
   *   first protein with the segment); deamidation; the exchange of I and L, or K and Q; a residue that no searched
   *   peptide holds.
   * - A variant that adds a cleavage site (e.g. Q61K) cuts its segment, and chance matches of its short peptides are more
   *   frequent and score higher than those of the whole segment. Its nulls add a site as well (K or R elsewhere in the
   *   segment), one per position and residue. Segments of up to 15 residues without enough of them get the other nulls.
   * - The nulls are searched with the variants, as windows with decoys of their own, in every protein of the locus with
   *   other neighbouring segments. mapToParents() removes their hits (and those of their decoys) before rescoring, FDR,
   *   protein inference and output. They have competed for the spectra, though: a spectrum whose reported hits are all
   *   nulls has no PSM, and they count as candidates in the features delta_score, hyperscore_zscore and
   *   ln_num_candidates of the other hits.
   * - The score of a locus is the best one over all searched runs among the best hits of the spectra with the variant
   *   residue in the peptide; likewise that of its nulls. The locus wins if it beats all its nulls. The score of a hit is
   *   its matched prefix and suffix ions over the square root of its length (the search engine score, which grows with
   *   the length, without these annotations: annotate:PSM). Not counted: a hit of which some variable modifications make up
   *   for the mass shift (S -> A or Y -> F with an oxidized M, also if two are): it has the composition of the reference
   *   peptide with the others. Nor one that has nearly (0.05 Da) that composition, unless the peptide ends at the variant
   *   residue: Q -> K (without a cut at the K), or L -> P and D -> V with an oxidized M. (They remain PSMs of the variant.)
   *   Nor a peptide that a protein of the database has as well (with I and L exchanged, it is not searched: excludedPeptides()).
   * - Sorted by the higher of the two scores, the FDR of the first loci is estimated as (1 + losing loci) / (nulls * winning
   *   loci) (Emery et al., RECOMB 2020, max method). getLocusQValues() has the q-values.
   * The q-value is that of the locus: which of its variants it is, only the fragment ions between them tell
   * (storeVariantStatus()). It needs nulls that are as likely matched by chance as the annotated variants. A variant that
   * something common imitates is matched more often, and its q-value is too small. The loci with a small q-value are
   * therefore candidates to be confirmed (see database:peff_nulls), not results at that FDR: in two tests with known
   * genotypes, about 3 % and 7 % of those with a q-value of at most 0.05 were false, and far more of those whose reference
   * peptide has many PSMs. Known causes:
   * - a modification of the reference residue with its mass shift (storeVariantStatus() lists them), or one of another
   *   residue or of a peptide terminus (not listed);
   * - the loss of NH3 at an N-terminal Q or C, which L -> P in such a peptide resembles, one 13C peak on (listed). With
   *   Gln->pyro-Glu (N-term Q) and Ammonia-loss (N-term C) as variable modifications of the search, the reference peptide
   *   competes for these spectra, which removes most of these matches;
   * - an isotope peak of the reference peptide: its monoisotopic peak resembles the first 13C peak of a variant D -> N or
   *   E -> Q, its third and fourth 13C peaks resemble P -> T;
   * - the loss of H2O, which D -> N or E -> Q together with the loss of NH3 at an N-terminal Q or C equals (e.g.
   *   Glu->pyro-Glu and an N-terminal E -> Q). No null has the mass shift of D -> N and E -> Q, so nothing corrects for them.
   */
  class OPENMS_DLLAPI ProSEPEFF
  {
  public:
    /// The search settings that decide where windows are cut
    struct Settings
    {
      std::string enzyme = "Trypsin";                                                     ///< the enzyme of the search
      Size peptide_max_length = 40;                                                       ///< peptide:max_size (0 = no maximum)
      /// Whether the decoys keep the residues of every cleavage segment in place (DecoyGenerator::reversePeptides() with a
      /// specific digestion, or keep_termini); false: the decoy of an entry is the whole entry reversed (non-specific
      /// searches). With 'unspecific cleavage' or 'no cleavage' the decoys are whole entries reversed anyway.
      bool segment_decoys = true;
      /// peptide:clip_nterm_methionine: a generated decoy keeps an initial M in place
      bool clip_nterm_methionine = true;
      /// The fixed modifications of the search: a variant whose residue one of them turns into the reference residue
      /// is the reference (not searched, reason "equivalent_to_reference", see referenceEquivalentSubstitutions())
      StringList fixed_modifications;
      /// The variable modifications of the search: one that turns the variant residue into the reference residue is
      /// not applied at the variant residue of the window (modificationExclusions()), the others are
      StringList variable_modifications;
      /// peptide:min_size and peptide:missed_cleavages: a variant none of whose peptides is in the length range is not
      /// searched (reason "no_distinguishing_peptide"; not checked for a non-specific digestion). 0: not checked
      Size peptide_min_length = 0;
      Size missed_cleavages = 2;
      /// Whether both ends of a peptide are cleavage sites (false: one of them, or none without segment_decoys)
      bool full_specificity = true;
      /// The proteins and variants to search (database:peff_targets), e.g. "P01116", "P01116:G12D"; empty: all. A protein
      /// is given by its identifier or a part of it between '|' or ':' (e.g. P01116 for sp|P01116|RASK_HUMAN), a variant
      /// with or without the residue it replaces ("12D"; a wrong one is no variant of the protein).
      StringList targets;
      Size nulls = 0; ///< null substitutions per locus for the q-values of the variants (database:peff_nulls), 0: none
    };

    /// A window (target or decoy) of the database
    struct Window
    {
      std::string parent;            ///< identifier of the protein (decoy protein) the window comes from
      Size shift = 0;                ///< protein position of window position 0 (window positions + shift = protein positions)
      Size length = 0;               ///< number of residues of the window
      std::pair<Size, Size> region;  ///< [first, second): the window positions a peptide must overlap
      std::string variant;           ///< the variant, e.g. "R175H" (residue, 1-based protein position, variant residue)
      bool decoy = false;            ///< whether the window is the decoy of a window
      Size position = 0;             ///< window position of the variant residue (of the target window)
      double mass_shift = 0.0;       ///< the mass difference of the variant, with the fixed modifications (0: a stop codon)
      Int locus = -1;                ///< index of its locus (getLoci()), -1: none
      bool null = false;             ///< whether the variant is a null of its locus (or the decoy of one)
    };

    /// What the nulls test: a mass shift of a cleavage segment (see class description)
    struct Locus
    {
      std::string segment;           ///< the cleavage segment of the protein, without the variant
      double shift = 0.0;            ///< the mass difference of the variants to it, with the fixed modifications
      std::vector<Size> variants;    ///< its variants (indices in getVariantStatus())
      Size nulls = 0;                ///< its nulls (0: not tested, the segment has not enough of them, or no searched
                                     ///< peptide of the protein holds it)
      bool testable = false;         ///< with Settings::nulls: whether a searched peptide can count for its score (see class
                                     ///< description): one that holds the variant residue, or for K -> Q and Q -> K ends there,
                                     ///< and is none of a protein (also with I and L exchanged)
    };

    /// The kind of an annotated variant
    enum class VariantKind
    {
      SIMPLE,    ///< \\VariantSimple to a residue
      STOP_GAIN, ///< \\VariantSimple to a stop codon (`*`)
      COMPLEX    ///< \\VariantComplex (insertion, deletion, multi-residue substitution)
    };

    /// An annotated variant of the database: whether it is searched, and why not
    struct VariantStatus
    {
      std::string protein;        ///< identifier of the protein
      Size position = 0;          ///< 1-based protein position (a complex variant: its first residue)
      char reference = '\0';      ///< the residue of the protein at the position ('\0': complex, or out of range)
      std::string variant;        ///< e.g. `R175H`, `Q13*`, `120-122|AG` (complex: start-end|replacement)
      VariantKind kind = VariantKind::SIMPLE;
      bool searched = false;      ///< whether a window holds it
      /// why it is not searched (empty if searched): out_of_range, unknown_residue (it or the reference residue has no
      /// known mass, e.g. X), same_as_reference,
      /// stop_at_first_residue, complex_not_supported, equivalent_to_reference (a fixed modification turns the variant
      /// residue into the reference residue), isobaric_to_reference (I and L), equivalent_to_modified_reference (a
      /// modification of the reference residue gives the variant residue), no_distinguishing_peptide
      std::string reason;
      std::string window;         ///< identifier of its window (if searched)
      Int locus = -1;             ///< index of its locus (getLoci()); -1: none (not searched, a stop codon, or no segments)
      Size segment_position = 0;  ///< position of the variant residue in the segment of the locus
      double shift = 0.0;         ///< the mass difference to the reference residue, with the fixed modifications (substitutions)
      double modification_shift = 0.0; ///< the same to the unmodified reference residue: the mass of a modification of it
                                       ///< that looks like the variant
    };

    /// The PSMs of an annotated variant in the hits of one or more runs (see countPSMs())
    struct VariantCounts
    {
      Size psms = 0;                   ///< target PSMs (best hit of a spectrum) with the variant
      Size passing_psms = 0;           ///< ... of them at a q-value <= the threshold (all, without q-values)
      Size passing_runs = 0;           ///< runs with at least one of them
      double best_q = -1.0;            ///< the best q-value of its PSMs (-1: no PSM, or no q-values)
      Size reference_passing_psms = 0; ///< target PSMs without a variant, at q <= the threshold, whose evidence on the
                                       ///< protein covers the variant position with the reference residue there (the
                                       ///< reference sequence is observed)
      bool annotated = false;          ///< whether one of the passing PSMs has fragment annotations (annotate:PSM), without
                                       ///< which the next two say nothing
      Size flanking_ions = 0;          ///< of the two bonds next to the variant residue, those with a matched fragment ion in
                                       ///< one passing PSM (the best of them; 1 at most at a peptide terminus)
      std::vector<Size> not_separated; ///< the other variants of its locus (indices in getVariantStatus()) that no matched
                                       ///< fragment ion of a passing PSM tells apart from it (I and L at one position: never)
    };

    /// Name of the meta value of the hits of variant peptides
    static const std::string& variantMetaValue();

    /// Name of a VariantKind as storeVariantStatus() writes it (simple, stop_gain, complex)
    static std::string kindName(VariantKind kind);

    /// A substitution that one of the searched modifications makes identical to the reference (see
    /// referenceEquivalentSubstitutions())
    struct EquivalentSubstitution
    {
      char variant = '\0';      ///< the variant residue, which the modification modifies
      char reference = '\0';    ///< the residue it then equals (same elemental composition)
      std::string modification; ///< the modification, as named in @p modifications
    };

    /**
     * @brief The substitutions reference -> variant that a modification of the variant residue turns back into the
     * reference: the variant residue with the modification has the elemental composition of the reference residue (e.g.
     * E -> Q with Deamidated (Q), D -> N with Deamidated (N)).
     *
     * Such a variant peptide, modified there, is the reference peptide: it matches every spectrum of the reference
     * peptide as well and cannot be told apart from it. Residue modifications only (not terminal ones without residue).
     *
     * @param[in] modifications Modification names as ModifiedPeptideGenerator::getModifications() takes them (e.g. the
     *            fixed and the variable modifications of the search)
     */
    static std::vector<EquivalentSubstitution> referenceEquivalentSubstitutions(const StringList& modifications);

    /// Separator between the identifier of a protein and the variant in the identifier of its windows
    static const std::string& windowSeparator();

    /**
     * @brief Appends a window to @p db for every simple variant of its entries (and remembers the windows).
     *
     * The variants are read from the descriptions of the entries (PEFFFile::parseFASTAEntry()); entries without
     * \\VariantSimple are skipped quickly. A window is named by its protein, windowSeparator() and the variant (e.g.
     * "sp:P04637_VAR_R175H", with a number appended if that identifier exists already). Repeated variants of an entry
     * (same position and residue) give one window. The windows of the nulls (Settings::nulls) follow after them. The
     * variants that Settings::targets does not name are neither searched nor recorded.
     *
     * @param[in,out] db The target entries (no decoys): the windows are appended
     * @param[in] settings The settings of the search
     * @return The number of windows of variants added (without those of the nulls)
     * @exception Exception::InvalidParameter with Settings::nulls but without cleavage segments (Settings::segment_decoys)
     */
    Size addVariantWindows(std::vector<FASTAFile::FASTAEntry>& db, const Settings& settings);

    /**
     * @brief Remembers the decoys of the windows: the entries of @p db named @p decoy_prefix followed by the identifier
     * of a window (as ProSE generates them).
     */
    void addDecoys(const std::vector<FASTAFile::FASTAEntry>& db, const std::string& decoy_prefix);

    /// Number of windows (targets and decoys)
    Size size() const { return windows_.size(); }

    /// Number of windows of targets (@p decoys false) or of decoys
    Size size(bool decoys) const;

    /// Whether there are no windows
    bool empty() const { return windows_.empty(); }

    /// The window with identifier @p identifier, or nullptr
    const Window* find(const std::string& identifier) const;

    /// The regions of the windows, for FragmentIndex::setPeptideRegions()
    std::shared_ptr<const FragmentIndex::PeptideRegions> peptideRegions() const { return regions_; }

    /// The peptides not to index for the windows (FragmentIndex::setPeptideRegions()): a protein of the database has them with
    /// I and L exchanged, but none with the same sequence. No spectrum tells the two apart, so only that of the protein is
    /// searched. (Unless the variant is at a terminus of its protein and has a protein-terminal modification: not searched
    /// either.) Their decoys are searched. Empty for a non-specific digestion.
    std::shared_ptr<const FragmentIndex::ExcludedPeptides> excludedPeptides() const { return excluded_peptides_; }

    /**
     * @brief The variable modifications not to apply at the variant residue of a window, for
     * FragmentIndex::setModificationExclusions(): those that turn it into the reference residue
     * (referenceEquivalentSubstitutions() of Settings::variable_modifications). The decoy windows keep them (more decoy
     * candidates than target ones there, not fewer).
     */
    std::shared_ptr<const FragmentIndex::ModificationExclusions> modificationExclusions() const { return exclusions_; }

    /**
     * @brief Maps the hits of windows to their proteins (see class description).
     *
     * For every evidence of a window: dropped if the peptide does not overlap the window's region (a peptide of the
     * protein, which has its own evidence) or carries an excluded modification (modificationExclusions()) at the variant
     * residue (the reference peptide then, e.g. found there by PeptideIndexing), otherwise moved to the protein (decoy protein) at the protein position (with
     * the residues before and after it in the window). Repeated evidences are merged. 'protein_references' and
     * 'target_decoy' are updated as PeptideIndexing sets them. The protein hits of windows are replaced by hits of their proteins (if not present).
     * A hit gets variantMetaValue() unless another entry has the peptide, too.
     *
     * With nulls, the scores of the loci are updated with the best hit of every spectrum (so the hits must have the search
     * engine scores, best first), then the hits that only windows of nulls hold are removed, and identifications
     * left without a hit. Called for every run of a search: the scores are the best over the runs.
     */
    void mapToParents(std::vector<ProteinIdentification>& protein_ids, PeptideIdentificationList& peptide_ids) const;

    /// The loci of the searched variants (without stop codons), see class description
    const std::vector<Locus>& getLoci() const { return loci_; }

    /// The q-value of every locus (getLoci()) from the runs that mapToParents() has seen: that of a winning locus, 1 for a
    /// losing one, -1 for one that is not tested or without a hit that counts (neither of its variants nor of its nulls)
    std::vector<double> getLocusQValues() const;

    /**
     * @brief The q-values of loci that compete with @p nulls nulls each.
     *
     * A locus wins if its score is higher than the best one of its nulls (a tie loses). In the order of the higher of both
     * scores (losing loci first among equal ones), the estimate at a locus is (1 + losing) / (nulls * winning) of the loci
     * up to it; its q-value is the smallest estimate at it or after it.
     *
     * @param[in] scores Per locus, its score and the best score of its nulls (-infinity: no match)
     * @param[in] nulls The nulls per locus
     * @return Per locus the q-value (at most 1), 1 if it loses, -1 without any match
     */
    static std::vector<double> competitionQValues(const std::vector<std::pair<double, double>>& scores, Size nulls);

    /// Every annotated variant that addVariantWindows() read, in database order, with whether it is searched
    const std::vector<VariantStatus>& getVariantStatus() const { return status_; }

    /**
     * @brief Counts the PSMs of every annotated variant (getVariantStatus(), same order) in the hits of @p runs.
     *
     * The best hit of every spectrum counts (target hits only), after mapToParents(): a hit with variantMetaValue() for
     * the variants it names, a hit without it for the variants whose position one of its evidences covers (on the
     * protein) with the reference residue there (a variant peptide that another entry holds as well carries the variant
     * residue: no reference). The main score is the q-value if the identification's score type is a q-value (rescoring, FDR); otherwise
     * every PSM passes the threshold and best_q stays -1.
     *
     * @param[in] runs The identifications of each run
     * @param[in] q_threshold The q-value threshold of the passing PSMs
     */
    std::vector<VariantCounts> countPSMs(const std::vector<const PeptideIdentificationList*>& runs, double q_threshold) const;

    /**
     * @brief Writes getVariantStatus() with countPSMs() as a tab-separated table.
     *
     * Columns: protein, position, variant, kind, status (searched / not_searched), reason, window, psms,
     * psms_q (passing @p q_threshold), runs_q, best_q (empty without), reference_psms_q; then
     * - locus: the segment and the mass shift that are tested, e.g. "LVVVGAGGVGK+58.0055"
     * - variant_fdr: "tested", or why not: "off" (no nulls), "too_few_nulls" (Locus::nulls), "not_testable"
     *   (Locus::testable), "stop_gain" (empty: not searched)
     * - variant_q: the q-value of the locus over all runs, not an FDR to report the variant at (see class description), also
     *   for a variant without PSMs (that of the others of its locus); empty: not tested, or no hit that counts for its score
     *   or that of its nulls (see class description)
     * - flanking_ions: VariantCounts::flanking_ions (empty: no passing PSM with fragment annotations)
     * - not_separated_from: the variants of VariantCounts::not_separated, comma-separated
     * - similar_modifications: the UniMod modifications of the reference residue with the mass shift of the variant (within
     *   0.02 Da), comma-separated: a peptide of the reference with one of them looks (nearly) like the variant. For L -> P in
     *   a segment that starts with Q or C also the loss of NH3 there
     *
     * @exception Exception::UnableToCreateFile if @p filename cannot be written
     */
    void storeVariantStatus(const std::string& filename, const std::vector<const PeptideIdentificationList*>& runs,
                            double q_threshold) const;

  private:
    std::unordered_map<std::string, Window> windows_; ///< by identifier
    std::shared_ptr<FragmentIndex::PeptideRegions> regions_ = std::make_shared<FragmentIndex::PeptideRegions>();
    /// The decoy windows to be (addDecoys()), by the identifier of their target window
    std::unordered_map<std::string, Window> pending_decoys_;
    /// getVariantStatus()
    std::vector<VariantStatus> status_;
    /// modificationExclusions()
    std::shared_ptr<FragmentIndex::ModificationExclusions> exclusions_ = std::make_shared<FragmentIndex::ModificationExclusions>();
    /// excludedPeptides()
    std::shared_ptr<FragmentIndex::ExcludedPeptides> excluded_peptides_ = std::make_shared<FragmentIndex::ExcludedPeptides>();
    std::string decoy_prefix_;                    ///< of the last addDecoys()
    std::set<std::string> fixed_modifications_;   ///< Settings::fixed_modifications, by ResidueModification::getFullId()
    std::vector<Locus> loci_; ///< getLoci()
    Size nulls_ = 0;          ///< Settings::nulls
    /// Per locus, the best score of its variants and of its nulls over the runs (shared by copies, as the windows are)
    struct Scores;
    std::shared_ptr<Scores> scores_;
  };
} // namespace OpenMS
