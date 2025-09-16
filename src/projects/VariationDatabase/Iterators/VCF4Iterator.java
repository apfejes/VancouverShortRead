package src.projects.VariationDatabase.Iterators;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;

import java.util.HashMap;
import java.util.HashSet;
import java.util.Iterator;
import java.util.LinkedList;
import java.util.NoSuchElementException;

import src.lib.Constants;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.SNP;
import src.lib.objects.Tuple;

/**
 * @version $Revision: 3722 $
 * @author 
 */
public class VCF4Iterator implements Iterator<SNP>, SNPIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	
	static final int MIN_FIELDS = 8;
	static final int MAX_FIELDS = 9;
	
	
	LinkedList<SNP> buffer = null;
	
	
	public VCF4Iterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		this.buffer = new LinkedList<SNP>(); 
		if (display_version) {
			LB.Version("VCF 4.1 Snp Iterator", "$Revision: 3722 $");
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
	
	public Tuple<String, String> process_info(String[] info1){
		if (info1.length == 1 && !info1[0].contains("=")) {
			//don't work on vcf flags - this is a fake file.
		} else {
			for (String t : info1) {
				String[] kv = t.split("=");
				if (kv.length == 2) {
					return( new Tuple<String, String>(kv[0], kv[1]));
				}
				else if (kv.length == 1) {
					return( new Tuple<String, String>(kv[0], ""));
				}
			}
		}
		return null;
	}
	
	
	
	
	
	/**
	 * http://www.1000genomes.org/wiki/Analysis/Variant%20Call%20Format/vcf-variant-call-format-version-41
	 */
	

	/**
	 * Example from the link above.
	 * 
	 * ##FORMAT=<ID=HQ,Number=2,Type=Integer,Description="Haplotype Quality">
	 * #CHROM POS     ID        REF ALT    QUAL FILTER INFO                              FORMAT      NA00001        NA00002        NA00003
	 * 20     14370   rs6054257 G      A       29   PASS   NS=3;DP=14;AF=0.5;DB;H2           GT:GQ:DP:HQ 0|0:48:1:51,51 1|0:48:8:51,51 1/1:43:5:.,.
	 * 20     17330   .         T      A       3    q10    NS=3;DP=11;AF=0.017               GT:GQ:DP:HQ 0|0:49:3:58,50 0|1:3:5:65,3   0/0:41:3
	 * 20     1110696 rs6040355 A      G,T     67   PASS   NS=2;DP=10;AF=0.333,0.667;AA=T;DB GT:GQ:DP:HQ 1|2:21:6:23,27 2|1:2:0:18,2   2/2:35:4
	 * 20     1230237 .         T      .       47   PASS   NS=3;DP=13;AA=T                   GT:GQ:DP:HQ 0|0:54:7:56,60 0|0:48:4:51,51 0/0:61:2
	 * 20     1234567 microsat1 GTC    G,GTCT  50   PASS   NS=3;DP=9;AA=G                    GT:GQ:DP    0/1:35:4       0/2:17:2       1/1:40:3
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
			while ((line = br.readLine()) != null) {
				if (line.startsWith("#")) {
					if (line.startsWith("###fileformat=VCFv")) {	//if line isn't vcf 4.1, throw an error.
						 // ESCA-JAVA0049:
						if (!line.equalsIgnoreCase("##fileformat=VCFv4.1")) {
							LB.error("VCF4Iterator only supports VCFv4.1.  Header declares this file to be " + line);
							LB.die();
						}
					}
					continue;
				}
				this.linecount++;	
				String[] elements = line.split("\t", -1);				
				if (elements.length < MIN_FIELDS ) {
					LB.error("VCF 4.x requires at least "+ MIN_FIELDS + " : " + elements.length + " found.");
					LB.die();
				}
				if (elements.length > MAX_FIELDS +1) {
					LB.error("VCF 4.x can only be used for files containing a single data set and this one " +
							"appears to have " + (elements.length-MAX_FIELDS) );
					LB.die();
				}
				
				
				String chromosome	= elements[0];
				if (chromosome.startsWith("chr")) {
					chromosome = chromosome.substring(3);
				}
				int position 		= Integer.valueOf(elements[1]);
				//String id			= elements[2];
				
				if (elements[3].length() > 1) {
					continue;		//if the reference is more than one base, it's not a SNP/SNV.
				}
				
				char ref 			= elements[3].toUpperCase().charAt(0);	
				
				if (ref == '*' || ref == 'N' || ref == 'M' || ref == 'R') {
					continue;
				}
				
				
				String alt_obs		= elements[4].toUpperCase();  //comma separated list of snps.
				String qual			= elements[5];
				//String filter		= elements[6];
				String[] snv_info	= elements[7].split(";");		//handle NS, DP, AA
				// ESCA-JAVA0076: ignore "magic number warning"  Field 8 is field 8.
				String[] GT			= elements[8].split(":");
				// ESCA-JAVA0076: ignore "magic number warning"  Field 9 is field 9.
				String gtfields		= elements[9];
				
				
				if (gtfields.substring(0, 1).equals(".")) {
					continue;		//this is a non-snp-call.  Just ignore it.
				}
				String snp_sets		= gtfields.substring(0, 3);
				String[] tmp_which_snp = null;
				if (snp_sets.contains("|")) {
					tmp_which_snp = snp_sets.split("|");
				} else if (snp_sets.contains("/")) {
					tmp_which_snp = snp_sets.split("/");
				} else {
					LB.error("Unrecognized phasing string in VCF.  Expected either \"|\" or \"/\" but got "+ snp_sets);
					continue;
				}
				
				int[] which_snp = new int[tmp_which_snp.length];
				for (int x = 0; x < tmp_which_snp.length; x++) {
					which_snp[x] = Integer.valueOf(tmp_which_snp[x]);
				}
				
				boolean callable = false;
				for (int ws : which_snp) {
					if (ws > 0) {
						callable = true;
					}
				}
				if (!callable) {	//no snp to call, move to next line without failing.
					continue;
				}
				
				gtfields 			= gtfields.substring(2);
				String[] GT_info 	= gtfields.split(":");

				if (GT_info.length != GT.length) {
					LB.error("Genotype fields length does not match genotype field descriptions");
					LB.error("line: " + line);
					LB.die();
					
				}
				
				HashMap<String, String> keys = new HashMap<String, String>();
				
				
				
				//process flags:
				Tuple<String, String> flags = process_info(snv_info);
				if (flags != null) {
					keys.put(flags.get_first(), flags.get_second());
				}
				
				for (int x = 0; x < GT.length; x++) {			// will replace any fields with information from the genotype data.
					keys.put(GT[x], GT_info[x]);				// specifically, will replace the DP field, as you don't want the 
				}												// total DP, just the actual DP from the SNP of interest.

				//handle non-snp lines.  pass over them. 
				if (keys.containsKey("INDEL")) {
					continue;
				}	
				
				//error handling for manditory fields.
				if (!keys.containsKey("DP") || keys.get("DP").equals("")) {
					LB.error("This file does not contain the depth of the reads at the position of the variant being called." +
							"  Halting!");
					LB.error("line: " + line);
					LB.die();
				}
				if (!keys.containsKey("AC") || keys.get("AC").equals("")) {
					LB.error("This file does not contain the count of the reads containing the variant at the position " +
							"being called.  Halting");
					LB.error("line: " + line);
					LB.die();
				}
				
				//process other exceptions.
				
				//handle list of SNPs at this position.
				String[] alt_snps = alt_obs.split(",");
				String[] alt_cov = keys.get("AC").split(",");
				
				int all_alt_cov = 0;
				for (int c = alt_snps.length -1; c >= 0; c--) {

					all_alt_cov += Integer.valueOf(alt_cov[c]);
				}
				
				HashSet<Integer> called = new HashSet<Integer>();
				for (int ws : which_snp) {
					if (called.contains(ws)) {
						continue; //don't call duplicate values;
					} else {
						called.add(ws);
					}
					
					if (ws == 0) {
						/* This means that the snp called is the reference, and isn't actually a SNP! */
						continue;
					}
					if (alt_snps[ws-1].length() > 1) {
						LB.warning("SNP called for snp that is longer than one character - not a snp");
						LB.warning("line: " + line);
						continue;
					}
					
					S = new SNP(chromosome, position, alt_snps[ws-1].charAt(0), ref,
						(keys.containsKey("AC")) ? Integer.valueOf((keys.get("AC").split(","))[ws-1]) : -1, 
						(keys.containsKey("AC") && keys.containsKey("DP")) ? 		//depth - allel
						(Integer.valueOf(keys.get("DP")) - all_alt_cov) : -1,
						(keys.containsKey("DP")) ? Integer.valueOf(keys.get("DP")) : -1,
						-1, Double.valueOf(qual), -1, -1, -1, -1, -1);
					LB.debug("created new snp! : " + S.toString());
					buffer.add(S);
				}
				
				
				if (buffer.isEmpty()) {
					LB.debug("Last Line? : " + linecount);
					LB.debug(line);
					return null;
				} else {
					S = buffer.get(0);
					buffer.remove(0);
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

		if (buffer.isEmpty()) {
			return null;
		} else {
			S = buffer.get(0);
			buffer.remove(0);
			return S;
		}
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

}

		