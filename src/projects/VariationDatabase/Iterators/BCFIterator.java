package src.projects.VariationDatabase.Iterators;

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
import src.lib.objects.SNP;

/**
 * @version $Revision: 3513 $
 * @author 
 */
public class BCFIterator implements Iterator<SNP>, SNPIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	
	LinkedList<SNP> buffer = null;
	
	
	public BCFIterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		this.buffer = new LinkedList<SNP>(); 
		if (display_version) {
			LB.Version("VCF Snp Iterator", "$Revision: 3513 $");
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
	##INFO=<ID=DP4,Number=4,Type=Integer,Description="# high-quality ref-forward bases, ref-reverse, alt-forward and alt-reverse bases">
	##INFO=<ID=MQ,Number=1,Type=Integer,Description="Root-mean-square mapping quality of covering reads">
	##INFO=<ID=FQ,Number=1,Type=Float,Description="Phred probability of all samples being the same">
	##INFO=<ID=AF1,Number=1,Type=Float,Description="Max-likelihood estimate of the first ALT allele frequency (assuming HWE)">
	##INFO=<ID=AC1,Number=1,Type=Float,Description="Max-likelihood estimate of the first ALT allele count (no HWE assumption)">
	##INFO=<ID=HWE,Number=1,Type=Float,Description="Chi^2 based HWE test P-value based on G3">
	##INFO=<ID=CLR,Number=1,Type=Integer,Description="Log ratio of genotype likelihoods with and without the constraint">
	##INFO=<ID=UGT,Number=1,Type=String,Description="The most probable unconstrained genotype configuration in the trio">
	##INFO=<ID=CGT,Number=1,Type=String,Description="The most probable constrained genotype configuration in the trio">
	##INFO=<ID=PV4,Number=4,Type=Float,Description="P-values for strand bias, baseQ bias, mapQ bias and tail distance bias">
	##INFO=<ID=INDEL,Number=0,Type=Flag,Description="Indicates that the variant is an INDEL.">
	##INFO=<ID=PC2,Number=2,Type=Integer,Description="Phred probability of the nonRef allele frequency in group1 samples being larger (,smaller) than in group2.">
	##INFO=<ID=PCHI2,Number=1,Type=Float,Description="Posterior weighted chi^2 P-value for testing the association between group1 and group2 samples.">
	##INFO=<ID=PR,Number=1,Type=Integer,Description="# permutations yielding a smaller PCHI2.">
	##FORMAT=<ID=PL,Number=-1,Type=Integer,Description="List of Phred-scaled genotype likelihoods, number of values is (#ALT+1)*(#ALT+2)/2">
	#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  267-VAN-02-001-05
	10      51372   .       CA      C       144     .       INDEL;DP=24;AF1=1;AC1=2;DP4=0,0,10,13;MQ=20;FQ=-104     GT:PL:GQ        1/1:185,69,0:99
	10      55878   .       C       G       38.5    .       DP=4;AF1=1;AC1=2;DP4=0,0,4,0;MQ=26;FQ=-39       GT:PL:GQ        1/1:71,12,0:21
	10      56397   .       C       T       37.4    .       DP=11;AF1=1;AC1=2;DP4=2,0,5,3;MQ=24;FQ=-40;PV4=1,5.5e-06,1,0.17 GT:PL:GQ        1/1:70,13,0:23
	10      56957   .       C       T       71.2    .       DP=20;AF1=1;AC1=2;DP4=5,0,8,6;MQ=15;FQ=-43;PV4=0.13,3.3e-10,1,1 GT:PL:GQ        1/1:104,16,0:29
	10      57774   .       G       C       110     .       DP=19;AF1=1;AC1=2;DP4=0,0,3,14;MQ=19;FQ=-78     GT:PL:GQ        1/1:143,51,0:99
	10      59071   .       G       A       115     .       DP=12;AF1=1;AC1=2;DP4=0,0,5,7;MQ=22;FQ=-63      GT:PL:GQ        1/1:148,36,0:69
	10      59083   .       C       T       124     .       DP=12;AF1=1;AC1=2;DP4=0,0,5,6;MQ=23;FQ=-60      GT:PL:GQ        1/1:157,33,0:63
	 * 
	 * @return SNP object
	 */
	public SNP next() {
		String line = null;
		SNP S = null;
		if (!buffer.isEmpty()) {
			S = buffer.get(0);
			buffer.remove(0);
			return S;
		}
		//TODO: use the above format to write iterator.
		try {
			 // ESCA-JAVA0049: ignore nested depth.
			while ((line = br.readLine()) != null) {
				if (line.startsWith("#")) {
					continue;
				}
				this.linecount++;	
				
				String[] elements = line.split("\t", -1);				
				if (elements.length <  8 || elements.length > 10) {
					LB.error("VCF requires 8 to 10 tab delimited fields: " + elements.length + " found.");
					LB.die();
				}
				String chromosome	= elements[0];
				if (chromosome.startsWith("chr")) {
					chromosome = chromosome.substring(3);
				}
				int position 		= Integer.valueOf(elements[1]);
			//	String id			= elements[2];
				char ref 			= elements[3].toUpperCase().charAt(0);	
				
				if (ref == '*' || ref == 'N' || ref == 'M' || ref == 'R') {
					continue;
				}
				
				String alt_obs		= elements[4].toUpperCase();  //comma separated list of snps.
				String qual			= elements[5];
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
						if (kv.length == 2)	{
							keys.put(kv[0], kv[1]);
						} else if (kv.length == 1) {
							keys.put(kv[0], "");
						}
					}
				}
				if (keys.containsKey("INDEL")) {
						continue;
				}
				
				String[] alt_snps = alt_obs.split(",");					//handle list of SNPs at this position.
				int coverage = -1;
				if (keys.containsKey("DP")) {
					coverage = Integer.valueOf(keys.get("DP"));
				}				
				int refCount = -1;
				int snpCount = -1;
				if (keys.containsKey("DP4")) {
					String[] cov = keys.get("DP4").split(",");
					refCount = Integer.valueOf(cov[0]) + Integer.valueOf(cov[1]);
					snpCount = Integer.valueOf(cov[2]) + Integer.valueOf(cov[3]);
				}
				
				if (alt_snps.length > 1) {
					int all_alt_cov = 0;
					 // ESCA-JAVA0049:
					if (keys.containsKey("AC")) {
						String[] alt_cov = keys.get("AC").split(",");
						for (int c = alt_snps.length -1; c >= 0; c--) {
							all_alt_cov += Integer.valueOf(alt_cov[c]);
						}
					}
					
					for (int x = alt_snps.length -1; x >= 0; x--) {
						
						//do SNP stuff
						/*SNP(String chr, int pos, char alt, char cannon, int obs_snp, int obs_ref, int total,
								int misc, double quality, int hetrozygous, String id) {*/
						
						 S = new SNP(chromosome, position, alt_snps[x].charAt(0), ref,
								snpCount, 
								refCount,
								coverage,
								-1, Double.valueOf(qual), -1, -1, -1, -1, -1);
						buffer.add(S);
						
					}
					
					
				} else {
					 S = new SNP(chromosome, position, alt_obs.charAt(0), ref,
								snpCount, 
								refCount,
								coverage,
								-1, Double.valueOf(qual), -1, -1, -1, -1, -1);
					 return S;
				}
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
		
		return S;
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

	//just for testing
	public static void main(String arg[]){
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		BCFIterator bcf = new BCFIterator(LB, "/genesis/scratch/analysis/analysis8/INX540/meta_bwa/results/INX540_3_libs_dupsFlagged.varFilter");
		for (int i=0; i<10; i++){
			SNP s = bcf.next();
			LB.debug(s.toString() + "\t" + s.get_total_coverage());
		}
		bcf.close(false);
		LB.close();
	}
}

		