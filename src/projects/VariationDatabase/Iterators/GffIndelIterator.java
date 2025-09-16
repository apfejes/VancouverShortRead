package src.projects.VariationDatabase.Iterators;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;

import java.util.HashMap;
import java.util.Iterator;
import java.util.NoSuchElementException;
import java.util.Vector;

import src.lib.Constants;
import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;

/**
 * @version $Revision: 3282 $
 * @author
 */

public class GffIndelIterator implements Iterator<Indel>, IndelIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	Vector<Indel> buffer;

	public GffIndelIterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;

		try {
			br = new BufferedReader(new FileReader(filename));
		} catch (FileNotFoundException e) {
			LB.error("Can't find file " + filename);
			LB.die();
		}
		buffer = new Vector<Indel>();
	}

	public boolean mark() {
		try {
			br.mark(Constants.MARK_BUFFER_SIZE);
			return true;
		} catch (IOException ioe) {
			LB.error("Could not mark Input file for read buffer.");
			return false;
		}
	}

	public void remove() {
		throw new UnsupportedOperationException();
	}

	public void close(boolean verbose) {
		try {
			this.br.close();
		} catch (IOException io) {
			LB.warning("Could not close file");
			LB.warning("Message thrown by Java environment (may be null):"
					+ io.getMessage());
		}
		LB.notice(filename + " closed successfully");

	}

	private static HashMap<String, String> processAttributes(String raw) {
		HashMap<String, String> attributes = new HashMap<String, String>(13);
		String[] Fields = raw.split(";");
		for (String field : Fields) {
			String[] values = field.split("=");
			if (values.length == 2) {
				attributes.put(values[0], values[1]);
			}
		}
		return attributes;
	}
	
	

	/*
	 * Example lines:
	 * chr21   AB_SOLiD Large Indel Tool       deletion        43900614        43902043        1       .       .       
	 * 			deviation=206;stddev=6.12;ref_clones=-;dev_clones=55;zygosity=HOMOZYGOUS
	 * chr21   AB_SOLiD Large Indel Tool       deletion        43911080        43912593        1       .       .       
	 * 			deviation=209;stddev=11.35;ref_clones=-;dev_clones=188;zygosity=HOMOZYGOUS
	 * chr21   AB_SOLiD Large Indel Tool       deletion        43924918        43926942        1       .       .      
	 *  		deviation=536;stddev=8.53;ref_clones=-;dev_clones=16;zygosity=HOMOZYGOUS
	 * chr21   AB_SOLiD Large Indel Tool       deletion        43950777        43952638        1       .       .       
	 * 			deviation=464;stddev=20.74;ref_clones=-;dev_clones=126;zygosity=HOMOZYGOUS
	 * chr22   AB_SOLiD Large Indel Tool       deletion        310033  312667  1       .       .       
	 * 			deviation=1106;stddev=11.64;ref_clones=-;dev_clones=7;zygosity=HOMOZYGOUS
	 * chr22   AB_SOLiD Large Indel Tool       deletion        458637  460034  1       .       .       
	 * 			deviation=302;stddev=10.69;ref_clones=-;dev_clones=79;zygosity=HOMOZYGOUS
	 * chr22   AB_SOLiD Large Indel Tool       deletion        696681  698662  1       .       .       
	 * 			deviation=627;stddev=18.04;ref_clones=-;dev_clones=53;zygosity=HOMOZYGOUS
	 * chr22   AB_SOLiD Large Indel Tool       deletion        847017  848571  1       .       .       
	 * 			deviation=203;stddev=7.3;ref_clones=-;dev_clones=83;zygosity=HOMOZYGOUS
	 * chr22   AB_SOLiD Large Indel Tool       deletion        2137025 2142053 1       .       .       
	 * 			deviation=4007;stddev=74.47;ref_clones=35;dev_clones=22;zygosity=HETEROZYGOUS
	 */	 
	
	/*
	 * Example lines #2 :  /home/pubseq/seqdev/SOLiD/small_indel_predictions/WT002_indel-candidate-list-new.gff 
	 * chr1    AB_SOLiD Small Indel Tool       insertion_site  2076954 2076954 1       .       .       
	 * 				ID=112;ins_len=3;allele-call-pos=2076954;allele-call=/ATG;allele-pos=2076955;alleles=ATGATG/ATGATGATG;
	 * 				allele-counts=REF,2;tight_chrom_pos=2076954-2076954;loose_chrom_pos=2076954-2076960;no_nonred_reads=2;
	 * 				coverage_ratio=4.5000;experimental-zygosity=HEMIZYGOUS;experimental-zygosity-score=0.9261;
	 * 				run_names=L1_1_50_2_r,L1_1_50_2_r;bead_ids=748_614_463,2103_1273_1875;overall_qvs=84,100;
	 * 				no_mismatches=-1,-1;read_pos=9,27;from_end_pos=41,23;strands=-,-;tags=FRAG,FRAG;indel_sizes=3,3;
	 * 				non_indel_no_mismatches=NIL,NIL;unmatched-lengths=50,50;ave-unmatched=50.0000;anchor-match-lengths=NIL,NIL;
	 * 				ave-anchor-length=NIL;read_seqs=T20110132132130110132102110132110202110110112112132,
	 * 				T20022001102201100110110132132130110132112110132110;base_qvs=;non_indel_seqs=NIL,NIL;non_indel_qvs=
	 * chr1    AB_SOLiD Small Indel Tool       deletion        2147799 2147799 1       .       .       
	 * 				ID=113;del_len=1;allele-call-pos=2147799;allele-call=G/;allele-pos=2147797;alleles=TCGGGGGAC/TCGGGGAC;
	 * 				allele-counts=REF,4;tight_chrom_pos=none;loose_chrom_pos=2147799-2147803;no_nonred_reads=4;
	 * 				coverage_ratio=3.0000;experimental-zygosity=HEMIZYGOUS;experimental-zygosity-score=0.8688;
	 *				run_names=L1_1_50_2_r,L1_1_50_1_r,L1_1_50_1_r,L1_1_50_2_r;
	 *				bead_ids=1212_484_1694,783_1115_402,1414_511_1900,2031_452_1101;overall_qvs=50,88,100,45;
	 *				no_mismatches=-1,-1,-1,-1;read_pos=34,21,18,36;from_end_pos=16,29,32,14;strands=+,-,+,-;
	 *				tags=FRAG,FRAG,FRAG,FRAG;indel_sizes=-1,-1,-1,-1;non_indel_no_mismatches=NIL,NIL,NIL,NIL;
	 *				unmatched-lengths=50,50,50,50;ave-unmatched=50.0000;anchor-match-lengths=NIL,NIL,NIL,NIL;
	 *				ave-anchor-length=NIL;read_seqs=T30301110000301013022112031002022212300021121111022,
	 *				T20221111220111121120003212220200130211222310103000,T10221120310020222123000211211110221111220211020222,
	 *				T01000010112220201120221111220111121120003212220200;base_qvs=;non_indel_seqs=NIL,NIL,NIL,NIL;non_indel_qvs=
	 * chr1    AB_SOLiD Small Indel Tool       deletion        2152117 2152117 1       .       .       
	 * 				ID=114;del_len=1;allele-call-pos=2152117;allele-call=T/;allele-pos=2152115;alleles=ACTTTTTTTTTCT/ACTTTTTTTTCT;
	 * 				allele-counts=REF,3;tight_chrom_pos=2152117-2152122;loose_chrom_pos=2152117-2152125;no_nonred_reads=2;
	 * 				coverage_ratio=3.0000;experimental-zygosity=HEMIZYGOUS;experimental-zygosity-score=0.8688;
	 * 				run_names=L1_1_50_1_r,L1_1_50_2_r,L1_1_50_1_r;bead_ids=2099_465_377,682_534_1738,1414_1719_345;
	 * 				overall_qvs=45,45,90;no_mismatches=-1,-1,-1;read_pos=31,31,30;from_end_pos=19,19,20;strands=+,+,-;
	 * 				tags=FRAG,FRAG,FRAG;indel_sizes=-1,-1,-1;non_indel_no_mismatches=NIL,NIL,NIL;unmatched-lengths=50,50,50;
	 * 				ave-unmatched=50.0000;anchor-match-lengths=NIL,NIL,NIL;ave-anchor-length=NIL;
	 * 				read_seqs=T12203023030303021232330131321001200000002230332211,
	 * 				T12203023030303021232330131321001200000002230332213,
	 * 				T10223132233021112230032200000002100123130033232220;base_qvs=;non_indel_seqs=NIL,NIL,NIL;non_indel_qvs=
	 * chr1    AB_SOLiD Small Indel Tool       insertion_site  2163248 2163248 1       .       .       
	 * 				ID=115;ins_len=2;allele-call-pos=2163252;allele-call=/TC;allele-pos=2163249;
	 * 				alleles=TGTGTGTGTGTGTGTGTGTGTG/TGTGTCTGTGTGTGTGTGTGTGTG/NO_CALL;allele-counts=REF,1,1;
	 *				tight_chrom_pos=2163252-2163253;loose_chrom_pos=2163248-2163270;no_nonred_reads=2;
	 *				coverage_ratio=3.0000;experimental-zygosity=HEMIZYGOUS;experimental-zygosity-score=0.8688;
	 *				run_names=L1_1_50_1_r,L1_1_50_2_r;bead_ids=912_1092_70,531_546_1130;overall_qvs=57,100;
	 *				no_mismatches=-1,-1;read_pos=31,26;from_end_pos=19,24;strands=-,-;tags=FRAG,FRAG;indel_sizes=2,2;
	 *				non_indel_no_mismatches=NIL,NIL;unmatched-lengths=50,50;ave-unmatched=50.0000;anchor-match-lengths=NIL,NIL;
	 *				ave-anchor-length=NIL;read_seqs=T21111111203111111111111111111111112111113131311302,
	 *				T31111112031111111111111111122111122112031313113021;base_qvs=;non_indel_seqs=NIL,NIL;non_indel_qvs=
	 * chr1    AB_SOLiD Small Indel Tool       insertion_site  2238242 2238242 1       .       .       
	 * 				ID=116;ins_len=1;allele-call-pos=2238243;allele-call=G/CT;allele-pos=2238243;
	 * 				alleles=G/CT/NO_CALL;allele-counts=REF,3,1;tight_chrom_pos=none;loose_chrom_pos=2238242-2238243;
	 * 				no_nonred_reads=3;coverage_ratio=0.3333;experimental-zygosity=HOMOZYGOUS;experimental-zygosity-score=0.0000;
	 * 				run_names=L1_1_50_1_r,L1_1_50_2_r,L1_1_50_1_r,L1_1_50_1_r;
	 * 				bead_ids=492_209_833,2018_1752_904,637_1640_1382,2225_1149_1942;overall_qvs=100,100,73,93;
	 * 				no_mismatches=-1,-1,-1,-1;read_pos=28,28,11,31;from_end_pos=22,22,39,19;
	 * 				strands=+,+,+,-;tags=FRAG,FRAG,FRAG,FRAG;indel_sizes=1,1,1,1;
	 * 				non_indel_no_mismatches=NIL,NIL,NIL,NIL;unmatched-lengths=50,50,50,50;
	 * 				ave-unmatched=50.0000;anchor-match-lengths=NIL,NIL,NIL,NIL;ave-anchor-length=NIL;
	 * 				read_seqs=T13021302133220223213222131112321012223210022033232,
	 * 				T13021302133220223213222131112321012223210022033222,
	 * 				T01322213111232101222321002203323203110220223320222,T02332202101130232330222012322210323211131222312322;
	 * 				base_qvs=;non_indel_seqs=NIL,NIL,NIL,NIL;non_indel_qvs=
	 * 
	 * @return Returns an Indel object, which formats the above information as best as possible for easy retrieval
	 */
	
	/**
	 * This function returns the next valid indel in the file.
	 * 
	 * 
	 * @return Indel next indel.
	 */
	
	public Indel next() {
		String line = null;
		// Since a single line can return more than one SNP, check to see if
		// there is anything in the buffer.
		if (!buffer.isEmpty()) {
			return buffer.remove(0);
		}
		char type = ' ';
		try {
			while ((line = br.readLine()) != null) {
				if (line.startsWith("#")) {
					continue;
				}
				this.linecount++;
				String[] elements = line.split("\t");
				String chromosome = elements[0];
				if (chromosome.startsWith("chr")) {
					chromosome = chromosome.substring(3);
				}
				if (elements[2].contains("insertion")) {
					type = Indel.INSERT;
				} else if (elements[2].contains("deletion")) {
					type = Indel.DELETE;
				} else {
					LB.error("Second field is not \"SOLiD_diBayes\"");
					LB.die();
					continue;
				}

				// Start of the indel
				// int indelStart = Integer.valueOf(elements[3]);
				double score = Integer.valueOf(elements[5]);

				HashMap<String, String> attributes = processAttributes(elements[8]);
				
				int indelStart = 0;
				indelStart = Integer.valueOf(elements[3]);
				String[] tmpElements = attributes.get("loose_chrom_pos").split("-");

				 /* In case the indel strings are repeated the exact position of
				 the indel in unknown therefore a range is assigned.*/
				
				int regionStart = Integer.valueOf(tmpElements[0]);
				int regionEnd = Integer.valueOf(tmpElements[1]);
				int indelLength = -1;
				if (type == Indel.DELETE) {
					indelLength = Integer.valueOf(attributes.get("del_len"));
					if (indelStart < regionStart ) {
						LB.warning("loose chromosome position does not include deletion start " + indelStart);
						regionStart = indelStart;
					}
					if (indelStart + indelLength - 1 > regionEnd + indelLength ) {
						LB.warning("loose chromosome position does not include deletion end " + indelStart);
						regionEnd = indelStart + indelLength - 1;						
					}
					
				} else if (type == Indel.INSERT) {
					indelLength = Integer.valueOf(attributes.get("ins_len"));
					if (indelStart < regionStart ) {
						LB.warning("loose chromosome position does not include insertion start " + indelStart);
						regionStart = indelStart;
					}

				} else {
					LB.error("The indel type must be insert or delete");
					LB.die();
				}

				int refCov = 0;
				int indelCov = 0;
				
				if (attributes.containsKey("allele-counts")) {
					tmpElements = attributes.get("allele-counts").split(",");
					try {
			            refCov = Integer.parseInt(tmpElements[0]);	            
			        } catch (NumberFormatException ex) {
			        	refCov = 0;
			        }
					try {
			            indelCov = Integer.parseInt(tmpElements[1]);	            
			        } catch (NumberFormatException ex) {
			        	indelCov = 0;
			        }
				}
				
				String manualComments = null;
				if (attributes.containsKey("no_nonred_reads")) {
					manualComments = "unique-obs-reads:" + attributes.get("no_nonred_reads");
				}
				
				int totalCov = refCov + indelCov;
				String z = attributes.get("experimental-zygosity");
				int zygosity = -1;
				if (z.contains("HOMO")){
					zygosity = 0;
				} else if (z.contains("HET")){
					zygosity = 1;
				} else if (z.contains("HEMI")){
					zygosity = 2;
				}
				
				if (type == Indel.INSERT) {		// extract the inserted string
					tmpElements = attributes.get("allele-call").split("/");
					for (int i = 1; i < tmpElements.length; i++) {
						buffer.add(new Indel(chromosome, indelStart,
								indelLength, regionStart, regionEnd,
								tmpElements[i], manualComments, totalCov, refCov, indelCov, type, score, zygosity));
					}
				} else {				// no need to store the indel sequence in case of deletion
					buffer.add(new Indel(chromosome, indelStart, indelLength,
							regionStart, regionEnd, null, manualComments, totalCov, refCov, indelCov, type, score, zygosity));
				}
				break; 					// finished reading the next record in the file
			}
			if (line == null) {
				throw new NoSuchElementException("Could not get any more reads.");
			}
		} catch (IOException io) {
			LB.error("Error occured on line " + this.linecount);
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		} catch (NumberFormatException nfe) {
			LB.error("Number format exception error occured on line " + this.linecount);
			LB.error(line);
			LB.error("Message thrown by Java environment (may be null):" + nfe.getMessage());
			LB.die();
		}
		if (buffer.size() >= 1) {
			return buffer.remove(0);
		} else {
			LB.debug("Throwing an exception.");
			throw new NoSuchElementException("Could not get any more reads.");
		}
	}

	public boolean hasNext() {
		if (buffer.size() >= 1) {
			return true;
		}
		try {
			return br.ready();
		} catch (IOException io) {
			LB.error("Could not determine status of IndelIterator");
			LB.error("Message thrown by Java environment (may be null):"
					+ io.getMessage());
			LB.die();
		}
		return false;
	}

	public static void main(String[] args) {
		String input = "/home/pubseq/seqdev/SOLiD/small_indel_predictions/WT002_indel-candidate-list-new.gff";
		String output = "/home/alirezak/temp/indel.itr.text";
		LB = Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:  ignore addition of System.out to print stream.
		LB.addPrintStream(System.out);
		FileOut out = null;
		out = new FileOut(LB, output, display_version);
		LB.notice("running");
		GffIndelIterator itr = new GffIndelIterator(LB, input);
		IterableIterator<Indel> gffi = new IterableIterator<Indel>(itr); 
		for (Indel in : gffi) {
			out.writeln(in.toString());
		}
	}
}
