package src.lib.analysisTools;


import java.util.ArrayList;
import java.util.List;

import org.ensembl.datamodel.Exon;
import org.ensembl.datamodel.Location;
import org.ensembl.datamodel.Sequence;
import org.ensembl.datamodel.Transcript;
import org.ensembl.datamodel.Translation;

import org.ensembl.util.SequenceUtil;


import src.lib.Utilities;
import src.lib.ioInterfaces.Log_Buffer;

/**
 * @version $Revision: 3714 $
 * @author 
 */
public class SNP_Analysis {

	
	public void close() {}

	static final int TEN = 10;
	

	
	@SuppressWarnings("unchecked")
	public static ArrayList<String> is_junction(ArrayList<Exon> exons, String chromosome) { 
		ArrayList<String> results = new ArrayList<String>();
		for (Exon e : exons) {
			Location l = e.getLocation();
			List<Transcript> tr = e.getTranscripts();
			for (Transcript t: tr) {			
				results.add("jx:\t" + t.getDisplayName() + "\t" + chromosome + "\t" + l.getStart() + "\t" + l.getEnd());	
			}					
		}
		return results;
	}
	
	
	// ESCA-JAVA0138: too many parameters. 
	/**
	 * @param LB
	 * @param exons
	 * @param chromosome
	 * @param position
	 * @param canonical
	 * @param alt
	 * @return
	 */
	@SuppressWarnings("unchecked")
	public static ArrayList<String> is_coding(Log_Buffer LB, ArrayList<Exon> exons, String chromosome, int position,
			char canonical, char alt) {
		ArrayList<String> results = new ArrayList<String>();
		// ESCA-JAVA0049:
		// ESCA-JAVA0125:
		for (Exon ex : exons) {
			
			List<Transcript> transc = ex.getTranscripts();
			transcript:
			for (Transcript t : transc) {
				String Accession = t.getAccessionID();
				String Display = t.getDisplayName();
				List<Location> three_p = t.getThreePrimeUTR();
				if (three_p != null) {
					for (Location l_tp : three_p) {
						if (position >= l_tp.getStart() && position <= l_tp.getEnd()) {
							results.add("3UTR:\t" + chromosome + "\t" + position  + "\t" + Accession  + "\t" + Display);	
							continue transcript;
						}
					}
				}
				List<Location> five_p = t.getFivePrimeUTR();
				if (five_p != null) {
					for (Location l_fp : five_p) {
						if (position >= l_fp.getStart() && position <= l_fp.getEnd()){
							results.add("5UTR:\t" + chromosome + "\t" + position  + "\t" + Accession  + "\t" + Display);
							continue transcript;
						}
					}
				}

				StringBuffer NewTranscript = new StringBuffer();
				// ESCA-JAVA0269: This variable is actually used, it just isn't recognized by the Enerjy interface.
				StringBuffer OldTranscript = new StringBuffer();
				StringBuffer Mod_Exon = new StringBuffer();
				Translation t_translation = t.getTranslation();

				// ESCA-JAVA0049:
				List<Exon> exons_in_transc = t.getExons(); // get Exons for transcript
				boolean outOfRange = false;
				for (Exon e : exons_in_transc) {
					Sequence exon_seq = e.getSequence();
					Location el = e.getLocation(); // get start and end of exon
					int strand = el.getStrand();
					String exon_baseSeq = exon_seq.getString();
					OldTranscript.append(exon_baseSeq);
					Mod_Exon = new StringBuffer(exon_baseSeq);
					int exon_start = el.getStart();
					int exon_end = el.getEnd();

					if (position >= exon_start && position <= exon_end) {
						int pos_in_exon = 0;
						if (strand == -1) { // get relative position
							pos_in_exon = (exon_end - position);
							if (pos_in_exon >= Mod_Exon.length()){
								outOfRange = true;
							} else {
								Mod_Exon.setCharAt(pos_in_exon, Utilities.Flip_Base(alt));
							}
						} else {
							pos_in_exon = (position - exon_start);
							if (pos_in_exon >= Mod_Exon.length()){
								outOfRange = true;
							} else {
								Mod_Exon.setCharAt(pos_in_exon, alt);
							}
						}
						if (outOfRange){
							LB.warning("SNV position in exon is not within the range of the returned exon sequence: " + Mod_Exon);
						} else if (strand == 1 && canonical != exon_baseSeq.charAt(pos_in_exon)) {
							LB.warning("canonical not matching: can:" + canonical
									+ " mod_exon " + exon_baseSeq.charAt(pos_in_exon) + " strand: " + strand);
							LB.warning("Mod_Exon: " + exon_baseSeq.substring(
									 (pos_in_exon - TEN < 0) ? 0 : pos_in_exon-TEN,
									 (pos_in_exon + TEN >= exon_baseSeq.length()) ? exon_baseSeq.length() : pos_in_exon + TEN ));
						} else if (strand == -1 && canonical != Utilities.Flip_Base(exon_baseSeq.charAt(pos_in_exon))) {
							LB.warning("canonical not matching: can:" + canonical
									+ " mod_exon " + Utilities.Flip_Base(exon_baseSeq.charAt(pos_in_exon)) + " strand: " + strand);
							LB.warning("Mod_Exon: " + exon_baseSeq.substring(
									 (pos_in_exon - TEN < 0) ? 0 : pos_in_exon-TEN,
									 (pos_in_exon + TEN >= exon_baseSeq.length()) ? exon_baseSeq.length() : pos_in_exon + TEN ));
						}
					}
					if (!outOfRange){
						//skipping this exon.
						NewTranscript.append(Mod_Exon);
					}
				}
				if (t_translation != null) { // so long as this is actually a
												// coding exon, we'll process it
					String codingDNA = t_translation.getSequence().getString();
					// codingDNA is the coding part of the transcript
					codingDNA = Utilities.remove_spurious_Ns(codingDNA, "human");
					codingDNA = Utilities.remove_all_Xs(codingDNA);

					String peptide = t_translation.getPeptide();

					int index_start = OldTranscript.indexOf(codingDNA);
					int index_end = index_start + (codingDNA.length() - 1);
					if (index_start  < 0 || index_end < 0) {
						LB.error("Skipping transcript with index < 0");
						LB.error("index_start: " + index_start + "\tindex_end: "
								+ index_end + "\tMod_exon length: "
								+ Mod_Exon.length());
						continue;
					}
					String Mod_peptide = SequenceUtil.dna2protein(NewTranscript
							.substring(index_start, index_end - 1), true);
					codingDNA = Utilities.remove_spurious_Ns(codingDNA, "human");
					peptide = Utilities.remove_all_Xs(peptide);
					Mod_peptide = Utilities.remove_all_Xs(Mod_peptide);
					if (index_start == -1) {
						LB.warning("Can't find sequence in transcript: "
								+ Accession + " Error!");
						LB.warning("NewTranscript: " + NewTranscript);
						LB.warning("OldTranscript: " + OldTranscript);
						LB.warning("codingDNA:     " + codingDNA);
					} else {
						results.addAll(CoreFunctions.compare_transcripts(LB,
								Mod_peptide, peptide, NewTranscript.toString(), Accession, Display,
								chromosome, position, canonical, alt, index_start, index_end));
					}
				}
			}
		}
		return results;
	}


}
