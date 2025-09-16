package src.projects.VariationDatabase.LocationIterators;
import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;

import java.util.Iterator;
import java.util.NoSuchElementException;
import java.util.Vector;

import src.lib.Constants;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;
import src.projects.VariationDatabase.Iterators.GenericIndelIterator;
import src.projects.VariationDatabase.Iterators.IndelIterator;



/**
 * VCF iterator for dbsnp indels.
 * @version $Revision: 3296 $
 * @author alirezak
 */
public class VCFDBSNPIndelLocationIterator implements Iterator<Indel>, IndelIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;

	private Vector<Indel> buffer;

	public VCFDBSNPIndelLocationIterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		if (display_version) {
			LB.Version("dbSNP 129 Indel Indel Iterator", "$Revision: 3296 $");
			display_version = false;
		}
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
	public Indel next() {
		String line = null;
		Indel L = null;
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

				String ref 			= elements[3];		
				String [] alts		= elements[4].split(",");  //comma separated list of snps.
				double conQ = -1.0;
				
				if (!elements[5].contentEquals(".")){
					conQ = Double.valueOf(elements[5]);
				}

				int zygosity = -1;
				int refCov = -1;
				int indelCov = -1;
				int coverage = -1;


				for (String alt:alts) {
					if (alt.length() == ref.length()){
						//this must be an snp
						continue;
					}
					//process indels

					int start = position;
					int end = position;
					int length = Math.abs(ref.length() - alt.length());
					String insSequence = "";
					char indelType = ' ';
					if (ref.length() > alt.length()) {
						//this is a deletion.
						indelType = Indel.DELETE;

						if (ref.startsWith(alt)){
							//it is possible to determine the range of deletion.
							position += alt.length();
							start = position;
							end = start + length - 1;
							
						} else if (ref.endsWith(alt)){
							start = position;
							end = start + length - 1;
							
						} else {
							//it is not possible to determine the range of deletion.
							start = position;
							end = start + ref.length();
						}
						
					} else {
						//this is an insertion
						indelType = Indel.INSERT;

						if (alt.startsWith(ref)){
							//it is possible to determine the range of deletion.
							position = position + ref.length() - 1;
							start = end = position;
							insSequence = alt.substring(ref.length());
						} else if (alt.endsWith(ref)){
							//it is possible to determine the range of deletion.
							position --;
							start = end = position;
							insSequence = alt.substring(0, length);
						} else {
							//it is not possible to determine the range of deletion.
							start = position;
							end = start + ref.length();
						}
						
					} 
					buffer.add(new Indel(chromosome, position, length, start, end,
							insSequence, id, coverage , refCov, indelCov, indelType,
							conQ, zygosity));
				}
				if (buffer.size() != 0){
					L = buffer.get(0);
					buffer.remove(0);
					return L;
				}
				this.linecount++;

				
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

	//This is for testing purposes only
	public static void main(String[] args) {
		String input = "/projects/afejes/databases/dbsnp/2010-12-28/00-All.vcf";

		LB = Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:  ignore addition of System.out to print stream.
		LB.addPrintStream(System.out);
		LB.notice("running");

		int count = 0;
		GenericIndelIterator gsi = new GenericIndelIterator(LB, "dbsnp_vcf", 
				input);
		Indel i = null;

		while ((i = gsi.next()) != null) {
			if (count++ > 20){
				break;
			}
			System.out.println(i.toString());
		}	

	}

}

