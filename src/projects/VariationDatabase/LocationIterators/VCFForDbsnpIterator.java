package src.projects.VariationDatabase.LocationIterators;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;

import java.util.HashMap;
import java.util.Iterator;
import java.util.LinkedList;
import java.util.NoSuchElementException;

import src.lib.Constants;
import src.lib.ioInterfaces.Log_Buffer;

import src.projects.VariationDatabase.objects.Location;



/**
 * @version $Revision: 3456 $
 * @author 
 */
public class VCFForDbsnpIterator implements Iterator<Location>, LocationIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	
	LinkedList<Location> buffer = null;
	
	
	public VCFForDbsnpIterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;

		this.buffer = new LinkedList<Location>(); 
		if (display_version) {
			LB.Version("VCF Snp Iterator", "$Revision: 3456 $");
			LB.notice("Please note that the current implementation of the VCFForDbsnpIterator " +
					"does not migrate insertions or deletions to the database.");
			display_version = false;
		}
		try {
			br = new BufferedReader(new FileReader(filename));
		} catch (FileNotFoundException e) {
			LB.error("Can't find file " + filename);
			LB.die();
		}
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
			LB.warning("Message thrown by Java environment (may be null):" + io.getMessage());
		}
		LB.notice(filename + " closed successfully");
		
	}
	
	
	
	
	/** 
	 * Read in next line of the SNP file
	 * 
	 * Expected format:
	 *			There are 8 fixed fields per record, all tab delimited. Fixed fields are:
	 *  

	 *
	 *	1. CHROM chromosome: an identifier from the reference fasta file
	 *	2. POS position (1st base has position 1). Positions are sorted 
	 *			numerically, in increasing order, within each reference 
	 *			sequence CHROM.
	 *	3. ID A unique identifier where available, else '.'. If this is
	 *			a dbSNP variant it is encouraged to use the rs number.
	 *	4. REF reference base. One of A,C,G,T,N
	 *	5. ALT comma separated list of alternate non-reference alleles 
	 *			called on at least one of the samples. Options are 
	 *			A,C,G,T,Dn (for delete n bases starting with the base 
	 *			at POS), I<seq> where <seq> is a list of ACGT bases to 
	 *			be inserted just after the base at POS, '.' (period 
	 *			character) if there are not alternate alleles.
	 *	6. QUAL phred-scaled quality score for the assertion made in ALT.
	 *			i.e. give -10log_10 prob(call in ALT is wrong). If ALT 
	 *			is '.' (no variant) then this is -10log_10 p(variant), and
	 *			if ALT is not '.' this is -10log_10 p(no variant). High 
	 *			QUAL scores indicate high confidence calls. Although 
	 *			traditionally people use integer phred scores, we agreed to 
	 *			permit floating point scores to enable higher resolution 
	 *			for low confidence calls if desired.
	 *	7. FILTER filter: 0 if this position is not filtered, i.e. a call 
	 *			is made at this position. Otherwise a semicolon-separated 
	 *			list of codes for filters that fail. e.g. "q10;s50" might 
	 *			indicate that at this site the quality is below 10 and the 
	 *			number of samples with data is below 50% of the total number 
	 *			of samples
	 *	8. INFO additional information, encoded as a comma-separated series 
	 *			of 2-character keys with optional values in the format: 
	 *			<key>=<data>[,data]*. Fields could be e.g.:
	 *
	 *
	 * 				* AA ancestral allele, encoded as REF and ALT
	 * 				* AC allele count in genotypes, for each ALT allele,  
	 * 					in the same order as listed
	 * 				* AN total number of alleles in called genotypes
	 * 				* AF allele frequency for each ALT allele in the same  
	 * 					order as listed: use this when estimated from  
	 * 					primary data, not called genotypes
	 * 				* DP depth, e.g. D=154
	 * 				* MQ RMS mapping quality, e.g. MQ=52
	 * 				* BQ RMS base quality at this position
	 * 				* SB strand bias at this position
	 * 				* DB dbSNP membership
	 * 				* H2 membership in hapmap2
	 * 
	 * 
	 * Example: 
	 *   1       10327   rs112750067     T       C       .       .  
	 *   			     dbSNPBuildID=132;VP=050000020005000000000100;WGT=1;VC=SNP;R5;ASP
	 * 
	 * 
	 * @return SNP object
	 */
	public Location next() {
		String line = null;
		Location L = null;
		if (!buffer.isEmpty()) {
			L = buffer.get(0);
			buffer.remove(0);
			this.linecount++;
			return L;
		}
		//TODO: use the above format to write iterator.
		try {
			while ((line = br.readLine()) != null) {
				while (line.startsWith("#")) {		// skip lines marked as comments
					line = br.readLine();
				}			
					
				
				String[] elements = line.split("\t", -1);				
				if (elements.length !=  8) {
					LB.error("VCF requires 8 tab delimited fields: " + elements.length + " found.");
					LB.die();
				}
				String chromosome	= elements[0];
				if (chromosome.startsWith("chr")) {
					chromosome = chromosome.substring(3);
				}
				int position 		= Integer.valueOf(elements[1]);
				String id			= elements[2];
				
				if (elements[3].length() > 1) {
					continue;
				}
				
				
				char ref 			= elements[3].charAt(0);		
				String alt_obs		= elements[4];  //comma separated list of snps.
			//	String qual			= elements[5];
			//	String filter		= elements[6];
				String info			= elements[7];
				String[] tmp 		= info.split(";");
					//handle AC, AN, DP, BQ
				HashMap<String, String> keys = new HashMap<String, String>();
				if (tmp.length == 1 && !tmp[0].contains("=")) {
					//don't work on vcf flags - this is a fake file.
				} else {
					for (String t : tmp) {
						String[] kv = t.split("=");
						keys.put(kv[0], kv[1]);	
					}
				}
				
				String comment = process_keys(keys);
				
				String[] alt_snps = alt_obs.split(",");					//handle list of SNPs at this position.
				if (alt_snps.length > 1) {
					 // ESCA-JAVA0049:					
					for (int x = alt_snps.length -1; x > 0; x--) {					
						//do SNP stuff		
						if (alt_snps[x].length() == 1) {
							L = new Location(chromosome, position, ref, alt_snps[x].charAt(0), comment, id);
							buffer.add(L);
						}
					}
					if (alt_snps[0].length() == 1) {
						L = new Location(chromosome, position, ref, alt_snps[0].charAt(0), comment, id);
						this.linecount++;
						return L;
					} else {
						continue;
					}
				} else {
					if (alt_obs.length() == 1) {
						L = new Location(chromosome, position, ref, alt_obs.charAt(0), comment, id);
						this.linecount++;
						return L;
					}
				}
			} 

		} catch (IOException io) {
			LB.error("Error occured on line " + this.linecount);
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		}
		throw new NoSuchElementException("Could not get any more reads.");
	}
	
	public boolean hasNext() {
		try {
			return br.ready();
		} catch (IOException io){
			LB.error("Could not determine status of SNPIterator");
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		}
		return false;
	}

	
	
	private static String process_keys(HashMap<String, String> keys) {
		
		StringBuffer sb = new StringBuffer();
		/*		##INFO=<ID=RV,Number=0,Type=Flag,Description="RS orientation is reversed">*/
		if (keys.containsKey("RS")) {
			sb.append("RS;" );
		}
		/*		##INFO=<ID=NS,Number=1,Type=Integer,Description="Number of Samples With Data">*/
		if (keys.containsKey("NS")) {
			sb.append("Samples=" + keys.get("NS") + ";");
		}
		/*##INFO=<ID=AF,Number=.,Type=Float,Description="Allele Frequency">*/
		if (keys.containsKey("AF")) {
			sb.append("allele_freq=" + keys.get("AF") + ";");
		}
		/*##INFO=<ID=VP,Number=1,Type=String,Description="Variation Property">*/
		if (keys.containsKey("VP")) {
			sb.append("var.prop=" + keys.get("VP") + ";");
		}
		/*##INFO=<ID=dbSNPBuildID,Number=1,Type=Integer,Description="First SNP Build for RS"> */
		if (keys.containsKey("dbSNPBuildID")) {
			sb.append("dbsnp=" + keys.get("dbSNPBuildID") + ";");
		}
		/*##INFO=<ID=WGT,Number=1,Type=Integer,Description="
		 * Weight, 00 - unmapped, 1 - weight 1, 2 - weight 2, 3 - weight 3 or more">*/
		if (keys.containsKey("WG")) {
			int wg = Integer.valueOf((keys.get("WG")));
			if (wg == 0) {
				sb.append("weight=unmapped");
			} else {
				sb.append("weight=" + wg + ";");
			}
		}
		/*##INFO=<ID=VC,Number=1,Type=String,Description="Variation Class">*/
		if (keys.containsKey("VC")) {
			sb.append("var.class=" + keys.get("VC") + ";");
		}
		/*##INFO=<ID=CLN,Number=0,Type=Flag,Description="SNP is Clinical(LSDB,OMIM,TPA,Diagnostic)">*/
		if (keys.containsKey("CLN")) {
			sb.append("Clinical;");
		}
		/*##INFO=<ID=PM,Number=0,Type=Flag,Description="SNP is Precious(Clinical,Pubmed Cited)">*/
		if (keys.containsKey("PM")) {
			sb.append("pubmed cited;");
		}
		/*##INFO=<ID=TPA,Number=0,Type=Flag,
		 * Description="Provisional Third Party Annotation(TPA) (currently rs from PHARMGKB who will give phenotype data)">*/
		if (keys.containsKey("TPA")) {
			sb.append("3rd party anno.;");
		}
		/*##INFO=<ID=PMC,Number=0,Type=Flag,Description="Links exist to PubMed Central article">*/
		if (keys.containsKey("PMC")) {
			sb.append("Link2Pubmed;");
		}
		/*##INFO=<ID=S3D,Number=0,Type=Flag,Description="Has 3D structure - SNP3D table">*/
		if (keys.containsKey("S3D")) {
			sb.append("Prot.Struct;");
		}
		/*##INFO=<ID=SLO,Number=0,Type=Flag,Description="Has SubmitterLinkOut - From SNP->SubSNP->Batch.link_out">*/
		if (keys.containsKey("SLO")) {
			sb.append("SubmitterLinkOut;");
		}
		/*##INFO=<ID=NSF,Number=0,Type=Flag,Description="Has non-synonymous frameshift 
		 * A coding region variation where one allele in the set changes all downstream amino acids. FxnClass = 44">*/
		if (keys.containsKey("NSF")) {
			sb.append("NS-Frameshift;");
		}
		/*##INFO=<ID=NSM,Number=0,Type=Flag,Description="Has non-synonymous missense 
		 * A coding region variation where one allele in the set changes protein peptide. FxnClass = 42">*/
		if (keys.containsKey("NSM")) {
			sb.append("NS-Missense;");
		}
		/*##INFO=<ID=NSN,Number=0,Type=Flag,Description="Has non-synonymous nonsense 
		 * A coding region variation where one allele in the set changes to STOP codon (TER). FxnClass = 41">*/
		if (keys.containsKey("NSN")) {
			sb.append("NS-Terminal;");
		}
		/*##INFO=<ID=REF,Number=0,Type=Flag,Description="Has reference 
		 * A coding region variation where one allele in the set is identical to the reference sequence. FxnCode = 8">*/
		if (keys.containsKey("REF")) {
			sb.append("REF??;");
		}
		/*##INFO=<ID=SYN,Number=0,Type=Flag,Description="Has synonymous 
		 * A coding region variation where one allele in the set does not change the encoded amino acid. FxnCode = 3">*/
		if (keys.containsKey("SYN")) {
			sb.append("SYN;");
		}
		/*##INFO=<ID=U3,Number=0,Type=Flag,Description="In 3' UTR Location is in an untranslated region (UTR). FxnCode = 53">*/
		if (keys.containsKey("U3")) {
			sb.append("3UTR;");
		}
		/*##INFO=<ID=U5,Number=0,Type=Flag,Description="In 5' UTR Location is in an untranslated region (UTR). FxnCode = 55">*/
		if (keys.containsKey("U5")) {
			sb.append("5UTR;");
		}
		/*##INFO=<ID=ASS,Number=0,Type=Flag,Description="In acceptor splice site FxnCode = 73">*/
		if (keys.containsKey("ASS")) {
			sb.append("SS-Acceptor;");
		}
		/*##INFO=<ID=DSS,Number=0,Type=Flag,Description="In donor splice-site FxnCode = 75">*/
		if (keys.containsKey("DSS")) {
			sb.append("SS-Donor;");
		}
		/*##INFO=<ID=INT,Number=0,Type=Flag,Description="In Intron FxnCode = 6">*/
		if (keys.containsKey("INT")) {
			sb.append("Intron;");
		}
		/*##INFO=<ID=R3,Number=0,Type=Flag,Description="In 3' gene region FxnCode = 13">*/
		if (keys.containsKey("R3")) {
			sb.append("3'Gene;");
		}
		/*##INFO=<ID=R5,Number=0,Type=Flag,Description="In 5' gene region FxnCode = 15">*/
		if (keys.containsKey("R5")) {
			sb.append("5'Gene;");
		}
		/*##INFO=<ID=OTH,Number=0,Type=Flag,Description="Has other snp with exactly the same set 
		 * of mapped positions on NCBI refernce assembly.">*/
		if (keys.containsKey("OTH")) {
			sb.append("Duplicate?");
		}
		/*##INFO=<ID=CFL,Number=0,Type=Flag,Description="Has Assembly conflict. 
		 * This is for weight 1 and 2 snp that maps to different chromosomes on different assemblies.">*/
		if (keys.containsKey("CFL")) {
			sb.append("Assembly Conflict;");
		}
		/*##INFO=<ID=ASP,Number=0,Type=Flag,Description="Is Assembly specific. 
		 * This is set if the snp only maps to one assembly">*/
		if (keys.containsKey("ASP")) {
			sb.append("Assembly Specific;");
		}
		/*##INFO=<ID=MUT,Number=0,Type=Flag,Description="Is mutation 
		 * (journal citation, explicit fact): a low frequency variation that is cited in journal and other reputable sources">*/
		if (keys.containsKey("MUT")) {
			sb.append("cited, low freq.;");
		}
		/*##INFO=<ID=VLD,Number=0,Type=Flag,Description="Is Validated.  
		 * This bit is set if the snp has 2+ minor allele count based on frequency or genotype data.">*/
		if (keys.containsKey("VLD")) {
			sb.append("VALIDATED;");
		}
		/*##INFO=<ID=G5A,Number=0,Type=Flag,Description=">5% minor allele frequency in each and all populations">*/
		if (keys.containsKey("G5A")) {
			sb.append(">5% freq. all;");
		}
		/*##INFO=<ID=G5,Number=0,Type=Flag,Description=">5% minor allele frequency in 1+ populations">*/
		if (keys.containsKey("G5")) {
			sb.append(">5% freq. pop. subset;");
		}
		/*##INFO=<ID=HD,Number=0,Type=Flag,Description="Marker is on high density genotyping kit 
		 * (50K density or greater).  The snp may have phenotype associations present in dbGaP.">*/
		if (keys.containsKey("HD")) {
			sb.append("HD gen. kit.;");
		}
		/*##INFO=<ID=GNO,Number=0,Type=Flag,Description="Genotypes available. The snp has individual genotype (in SubInd table).">*/
		if (keys.containsKey("GNO")) {
			sb.append("Genotype avail.;");
		}
		/*##INFO=<ID=KGPilot1,Number=0,Type=Flag,Description="1000 Genome discovery(pilot1) 2009">*/
		if (keys.containsKey("KGPilot1")) {
			sb.append("1KGenome-Pilot1;");
		}
		/*##INFO=<ID=KGPilot123,Number=0,Type=Flag,Description="1000 Genome discovery all pilots 2010(1,2,3)">*/
		if (keys.containsKey("KGPilot123")) {
			sb.append("1KGenome-AllPilot");
		}
		/*##INFO=<ID=KGVAL,Number=0,Type=Flag,Description="1000 Genome validated by second method">*/
		if (keys.containsKey("KGVAL")) {
			sb.append("1KGenome-VALIDATED;");
		}
		/*##INFO=<ID=KGPROD,Number=0,Type=Flag,Description="1000 Genome production phase">*/
		if (keys.containsKey("KGPROD")) {
			sb.append("1KGenome-Production;");
		}
		/*##INFO=<ID=PH1,Number=0,Type=Flag,Description="Phase 1 genotyped: filtered, non-redundant">*/
		if (keys.containsKey("PH1")) {
			sb.append("phase1Genotype;");
		}
		/*##INFO=<ID=PH2,Number=0,Type=Flag,Description="Phase 2 genotyped: filtered, non-redundant">*/
		if (keys.containsKey("PH2")) {
			sb.append("phase2Genotype;");
		}
		/*##INFO=<ID=PH3,Number=0,Type=Flag,Description="Phase 3 genotyped: filtered, non-redundant">*/
		if (keys.containsKey("PH3")) {
			sb.append("phase3Genotype;");
		}
		/*##INFO=<ID=CDA,Number=0,Type=Flag,Description="Variation is interrogated in a clinical diagnostic assay">*/
		if (keys.containsKey("CDA")) {
			sb.append("Clin.diag.assay;");
		}
		/*##INFO=<ID=LSD,Number=0,Type=Flag,Description="Submitted from a locus-specific database">*/
		if (keys.containsKey("CDA")) {
			sb.append("Clin.diag.assay;");
		}
		/*##INFO=<ID=MTP,Number=0,Type=Flag,Description="Microattribution/third-party annotation(TPA:GWAS,PAGE)">*/
		if (keys.containsKey("MTP")) {
			sb.append("3rdPartyAnno.;");
		}
		/*##INFO=<ID=OM,Number=0,Type=Flag,Description="Has OMIM/OMIA">*/
		if (keys.containsKey("OM")) {
			sb.append("OMIM;");
		}
		/*##INFO=<ID=NOC,Number=0,Type=Flag,Description="Contig allele not present in SNP allele list. 
		 * The reference sequence allele at the mapped position is not present in the SNP allele list, adjusted for orientation.">*/
		if (keys.containsKey("NOC")) {
			sb.append("NOC;");
		}
		/*##INFO=<ID=WTD,Number=0,Type=Flag,Description="Is Withdrawn by submitter 
		 * If one member ss is withdrawn by submitter, then this bit is set.  
		 * If all member ss' are withdrawn, then the rs is deleted to SNPHistory">*/
		if (keys.containsKey("WTD")) {
			sb.append("WITHDRAWN;");
		}
		/*##INFO=<ID=NOV,Number=0,Type=Flag,Description="Rs cluster has non-overlapping allele sets. 
		 * True when rs set has more than 2 alleles from different submissions and these sets share no alleles in common.">*/
		if (keys.containsKey("NOV")) {
			sb.append("NOV;");
		}




		if (sb.length() > 0) {
			return sb.toString();
		} else {
			return null;
		}		
	}
	
	
	
	/**
	 * Ignoring this for now - bitfield contains only information redundant with that available in the flags.
	 * @param vp
	 * @return
	 */
	/*private static String process_bitfield(String vp) {
		
		byte[] b = vp.getBytes();
		if (b.length == 0) {
			return null;
		} else {
			//proces bitfield for dbsnp
			return null;
		}
	}
	*/
	
	
}

		