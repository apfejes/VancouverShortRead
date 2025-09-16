package src.lib.analysisTools;

import java.util.ArrayList;

import org.ensembl.util.SequenceUtil;

import src.lib.Chromosome;
import src.lib.Constants;
import src.lib.SNPDB;
import src.lib.Utilities;

import src.lib.ioInterfaces.Log_Buffer;
import src.lib.ioInterfaces.PSNPwriter;

import src.lib.objects.SNP;


/**
 * @version $Revision: 3489 $
 * @author 
 */
public class CoreFunctions {

	private CoreFunctions() {} 

	private static final float MIN_SHIFT_ACCEPT = 0.8f;
	
	// ESCA-JAVA0138:
	public static void compare_and_print_transcripts(Log_Buffer LB, String codingDNA,
			int index_start, String peptide, ArrayList<SNP> trans_snps,
			PSNPwriter psnpfile, int strand, StringBuffer NewTranscript,
			SNPDB[] SNP_list, String Accession, String Display,
			String chromosome, Chromosome chr) {
		int index_end = index_start + (codingDNA.length() - 1);
		StringBuffer Mod_Exon = null;
		String Mod_peptide = null;
		
		peptide = Utilities.remove_all_Xs(peptide);
		
		for (int q = 0; q < trans_snps.size(); q++) {	// loop over SNPS
			Mod_Exon = new StringBuffer(NewTranscript);
			SNP snp = trans_snps.get(q);
			if (strand == -1) { 					// reverse strand
				Mod_Exon.setCharAt(snp.get_misc_value(), Utilities.Flip_Base(snp.get_new_base()));
			} else {								// on forward Strand
				Mod_Exon.setCharAt(snp.get_misc_value(), snp.get_new_base());
			}
			Mod_peptide = SequenceUtil.dna2protein(Mod_Exon
					.substring(index_start, index_end - 1), true);
			int dex = peptide.indexOf("U");			//patch for seleno cysteins
			int startat = 0;						

			while (dex != -1 && dex < Mod_peptide.length()) {		//System.out.println("Found a U!"); 
				String tmp = Mod_peptide.substring(0, dex);
				tmp = tmp.concat("U");
				if (dex < Mod_peptide.length()-1) {
					tmp = tmp.concat(Mod_peptide.substring(dex+1));
				}
				Mod_peptide = tmp;							
				startat = dex+1;
				dex = peptide.indexOf("U", startat);
			}
			
			int pos = snp.get_position();
			char canonical_base = chr.get_base_at(pos);
			String snp_status = get_snp_info(LB, snp, SNP_list, canonical_base);
			
			/*check if the SNP causes a protein coding change*/
			if (!Mod_peptide.equals(peptide) && (peptide.length() == Mod_peptide.length())) {
				for (int p = 0; p < Mod_peptide.length(); p++) {
					if (Mod_peptide.charAt(p) != peptide.charAt(p)) {
						psnpfile.write_allsnp_file_change(chromosome,  snp,
								Accession, Display, snp_status,
								peptide, Mod_peptide, p, chr.get_As_at(pos-1),
								chr.get_Cs_at(pos-1), chr.get_Gs_at(pos-1), chr.get_Ts_at(pos-1));
					}
				}
			} else { 								// no protein coding change.
				psnpfile.write_allsnp_file_nochange(chromosome, snp, Accession, Display, snp_status );
				
			}
		}
	}
	
	private static int how_many_char_match(String a, String b) {
		int matching =0;
		for (int i = 0; i < Math.min(a.length(), b.length()); i++) {
			if (a.charAt(i) == b.charAt(i)) {
				matching += 1;
			}
		}
		return matching;
	}
	
	
	private static String try_shifts(String Mod_peptide, String peptide, String Mod_DNA_seq, int index_start, int index_end) {
		if (how_many_char_match(Mod_peptide.substring(0, 5), peptide.substring(0, 5)) < 3 ) {
			
			//System.out.println("Original DNA: ("+ Mod_DNA_seq.length() + ") - " + Mod_DNA_seq);
			//System.out.println("Expected seq: ("+ peptide.length() + ") - " + peptide);
			//System.out.println("1st pred seq: ("+ Mod_peptide.length() + ") - " + Mod_peptide);
			
			
			String Shift1 = SequenceUtil.dna2protein(Mod_DNA_seq.substring(index_start+1, index_end ), true);
			String Shift2 = SequenceUtil.dna2protein(Mod_DNA_seq.substring(index_start+2, index_end + 1), true);
			
			//System.out.println("Shift 1 seq : ("+ Shift1.length() + ") - " + Shift1);
			//System.out.println("Shift 2 seq : ("+ Shift2.length() + ") - " + Shift2);
			
			if ((double)how_many_char_match(peptide, Shift1)/peptide.length() > MIN_SHIFT_ACCEPT) {
				//System.out.println("Accepted peptide 1");
				return Shift1;
			}
			
			if ((double)how_many_char_match(peptide, Shift2)/peptide.length() > MIN_SHIFT_ACCEPT) {
				//System.out.println("Accepted peptide 2");
				return Shift2;
			}
			
			return null;
			
		} else {
			return Mod_peptide;
		}
	}
	
	
	public static ArrayList<String> compare_transcripts(Log_Buffer LB, String Mod_peptide,
			String peptide, String mod_dna_string, String Accession, String Display,
			String chromosome, int position, char canonical, char alt, int index_start, int index_end) {
		return compare_transcripts(LB, Mod_peptide, peptide, mod_dna_string, Accession, Display,
				chromosome, position, canonical, alt, index_start, index_end, 0);
	}
	
	
	// ESCA-JAVA0138:
	public static ArrayList<String> compare_transcripts(Log_Buffer LB, String Mod_peptide,
			String peptide, String mod_dna_string, String Accession, String Display,
			String chromosome, int position, char canonical, char alt, int index_start, int index_end, int recursion) {
	
		ArrayList<String> results = new ArrayList<String>();

		
		peptide = Utilities.remove_trailing_Xs(peptide);
		
		if (peptide.charAt(peptide.length() -1) == 'U') {
			peptide = peptide.substring(0, peptide.length() -1);
		}
		
		
		Mod_peptide = Utilities.incorporate_Us(peptide, Mod_peptide);
		

/*		Check to see if the function is recursing out of control.  There should be no excuse for it running
		more than three times in a row.  In that case, give a warning and throw as much information as is
		available.*/
		
		if (recursion > 3) {
			LB.error("recursed more than three times in compare transcripts.  Something is wrong.");
			LB.error("peptide     : " + peptide);
			LB.error("Mod_peptide : " + Mod_peptide);
			LB.error("mod_dna_string : " + mod_dna_string);
			LB.error("Accession   : " + Accession);
			LB.error("Display     : " + Display);
			LB.error("chromosome  : " + chromosome);
			LB.error("position    : " + position);
			LB.error("canonical   : " + canonical);
			LB.error("alt         : " + alt);
			LB.error("index_start : " + index_start);
			LB.error("index_end   : " + index_end);
			LB.error("recursion   : " + recursion);
			LB.die();
		}
		

		/*check if the SNP causes a protein coding change*/
		 // ESCA-JAVA0049:
		
		if (Mod_peptide.equals(peptide)) {
			results.add("syn:\t" + chromosome + "\t" + position  + "\t" + Accession  + "\t" + Display);
		} else if (!Mod_peptide.equals(peptide) && (peptide.length() == Mod_peptide.length())) {
			boolean shifted = false;
			for (int p = 0; p < Mod_peptide.length(); p++) {
				if (Mod_peptide.charAt(p) != peptide.charAt(p)) {	
					if (p == 0  && peptide.charAt(p) != 'M' && !shifted) {	
						// ESCA-JAVA0119:
						String New_peptide = try_shifts(Mod_peptide, peptide, mod_dna_string, index_start, index_end);
						shifted = true;
						if (New_peptide == null)
						{
							break;
						} else if ( ! New_peptide.equals(Mod_peptide)) {
							if (New_peptide.length() > Mod_peptide.length()) {	//do not allow bug from earlier affect the protein
																				//after performing a shift. eg. Constrain the length
								New_peptide = New_peptide.substring(0, Mod_peptide.length());
							}
							Mod_peptide = New_peptide;
							p--;										// restart the loop.
							continue;
						}
					}
					if (p == Mod_peptide.length() -1 && Mod_peptide.charAt(p) == 'X')     {
						//if final codon is lacking 3 bases, an X is produced - it's not a valid change.
						continue;
					}
					
					
					
					results.add(allsnp_change_string(chromosome, position,
							canonical, alt, Accession, Display, peptide,
							Mod_peptide, p));
				}
			}
		} else if (peptide.length() > Mod_peptide.length()){
			
			if (peptide.length() == Mod_peptide.length() + 1) {
				
//				LB.warning("Position: " + position);
//				LB.warning("Ensembl's peptide is one A.A. longer than expected.");
//				LB.warning("Peptide:  " + peptide);
//				LB.warning("Modified: " + Mod_peptide);			
				
				peptide = peptide.substring(0, Mod_peptide.length());
				
			} else {
				LB.warning("Truncating protein " + Display + " from ensembl length of " 
					+ peptide.length() + " to calculated length of " + Mod_peptide.length());
				peptide = peptide.substring(0, Mod_peptide.length());
			}
			//recursively try to compare transcripts again.
			recursion += 1;
			//LB.debug("recursion : " + recursion);
			return compare_transcripts(LB, Mod_peptide, peptide, mod_dna_string, Accession, Display,
					chromosome, position, canonical, alt, index_start, index_end, recursion);			
		} else if (Mod_peptide.length() == peptide.length() +1) {
//			LB.warning("Position: " + position);
//			LB.warning("Calculated peptide is one A.A. longer than expected (ensembl).");
//			LB.warning("Peptide: " + peptide);
//			LB.warning("Modified:" + Mod_peptide);				
			Mod_peptide = Mod_peptide.substring(0, peptide.length());
			
			recursion += 1;
			//LB.debug("recursion : " + recursion);
			//recursively try to compare transcripts again. 
			return compare_transcripts(LB, Mod_peptide, peptide, mod_dna_string, Accession, Display,
					chromosome, position, canonical, alt, index_start, index_end, recursion);
		
		
		} else {
			LB.warning("Did not know how to handle protein:" + Display);
			LB.warning("Peptide: " + peptide);
			LB.warning("Modified:" + Mod_peptide);			
			//results.add("syn:\t" + chromosome + "\t" + position  + "\t" + Accession  + "\t" + Display);
		}
		
		return results;
	}
	
	
	public static String allsnp_change_string(String chromosome, int position, char canonical, char alt, String Accession,
			String Display, String peptide, String Mod_peptide, int AA_loc){
		StringBuffer res = new StringBuffer();		
		res.append("ns:" + "\t");
		res.append(chromosome + "\t");
		res.append(position + "\t");
		res.append(canonical + "\t");
		res.append(alt + "\t");
		res.append(Accession + "\t"); 
		res.append(Display + "\t");
		res.append((AA_loc + 1) + "\t");
		res.append(peptide.charAt(AA_loc) + ">>>");
		res.append(Mod_peptide.charAt(AA_loc) + "\t");
		int r = ((AA_loc < Constants.PRINT_FLANK_SIZE) ? 0 : AA_loc - Constants.PRINT_FLANK_SIZE );
		while (r < AA_loc) {
			res.append(peptide.charAt(r));
			r++;
		}
		res.append("*" + peptide.charAt(AA_loc) + "*");
		for (r = AA_loc + 1; (r <= (AA_loc + 26) && (r < Mod_peptide
				.length())); r++) {
			res.append(peptide.charAt(r));
		}
		return res.toString();
	}

	
	
	
	
	private static String get_snp_info(Log_Buffer LB, SNP snp, SNPDB[] SNP_list, char canonical_base) {
		// check if in SNP_list
		int pos = snp.get_position();
		char alt_base = snp.get_new_base();
		int index = SNPDB.SNPbinarySearch(SNP_list, pos + 1);
		if (index != -1) {
			String Allele = SNP_list[index].get_details();
			if (Allele.length() < 3) {
				LB.warning("Allele found, no SNP! :" + Allele);
				return ("novel(nosnp)");
			} else {
				return (Utilities.is_expected_base(Allele,
						canonical_base, alt_base));
				// else, does not match - no known snp.
			}
		} else {
			return ("novel");
		}
	}
	

	
}
