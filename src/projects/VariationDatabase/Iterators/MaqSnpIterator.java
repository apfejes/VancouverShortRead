package src.projects.VariationDatabase.Iterators;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;

import java.util.Iterator;
import java.util.NoSuchElementException;
import java.util.Vector;

import src.lib.Constants;
import src.lib.Utilities;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.SNP;

/**
 * @version $Revision: 3496 $
 * @author 
 */
public class MaqSnpIterator implements Iterator<SNP>, SNPIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	Vector<SNP> buffer;
	
	public MaqSnpIterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		if (display_version) {
			LB.Version("MaqSnpIterator", "$Revision: 3496 $");
			display_version = false;
		}
		
		
		LB.error("Please Note that MAQ SNP calls do not contain sufficient information for inclusion in the SNP database. Please" +
				 " convert your data to SAM or BAM formats and use the SAM tools snp callers to include this data set in" +
				 " the snp database");
		LB.die();
		
		
		try {
			br = new BufferedReader(new FileReader(filename));
		} catch (FileNotFoundException e) {
			LB.error("Can't find file " + filename);
			LB.die();
		}
		buffer = new Vector<SNP>();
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
	 * chromosome      position ref    consen  qual    depth   hits    max q.  min q.  other  log lik. other.
	 * NC_002755.2     4378023 T       G       255     114     1.00    63      62      K       22      T
	 * NC_002755.2     4385802 N       G       157     83      1.00    63      62      S       107     C
	 * NC_002755.2     4386614 A       M       36      21      1.00    63      6       A       65      C
	 * NC_002755.2     4390730 G       A       255     117     1.00    63      62      R       33      G
	 * NC_002755.2     4392545 G       A       255     104     1.00    63      62      M       54      C
	 * NC_002755.2     4393168 T       G       255     142     1.00    63      62      N       67      N
	 * 
	 * 			1      7642099 T       C       36      3       15.00   63      36      N       46      N
	 * 
	 * @return SNP object
	 */
	public SNP next() {
		String line = null;
		Vector<SNP> S =  new Vector<SNP>();
		if (buffer.size() > 0) {
			return buffer.remove(0);
		}
		try {
			if ((line = br.readLine()) != null) {
				this.linecount++;	
				
				String[] elements = line.split("\t");				
				if (elements.length < 11) {
					LB.error("Lack of fields in SNP file provided");
				}
				String chromosome 	= elements[0];
				if (chromosome.startsWith("chr")) {
					chromosome = chromosome.substring(3);
				}
				int position 		= Integer.valueOf(elements[1]);
				char ref 			= elements[2].toUpperCase().charAt(0);		
				char obs			= elements[3].toUpperCase().charAt(0);
				
				if (ref == '*' || ref == obs || ref == 'N' || ref == 'M' || ref == 'R') {
					return next();
				}
				
				int qual			= Integer.valueOf(elements[4]);
				int depth			= Integer.valueOf(elements[5]);
				float hits			= Float.valueOf(elements[6]);
				//int maxq			= Integer.valueOf(elements[7]);
				//int min_q			= Integer.valueOf(elements[8]);
				//char other		= elements[9].charAt(0);
				//int log_likeli	= Integer.valueOf(elements[10]);
				//char other2		= elements[11].charAt(0);
				
				char[] snps = Utilities.non_canonical_expansion(obs);
				for (char o : snps) {
					if (o != ref) {						
						S.add(new SNP(chromosome, position, o, ref, Math.round(hits), depth - Math.round(hits),
						 depth, -1, Float.valueOf(qual), -1, -1, -1, -1, -1));
					}
				}
			} else {
				throw new NoSuchElementException("Could not get any more reads.");
			}
		} catch (IOException io) {
			LB.error("Error occured on line " + this.linecount);
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		}
		if (S.size() > 1) {
			SNP first_snp = S.remove(0);
			buffer.addAll(S);
			return first_snp;
		} else {
			return S.firstElement();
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

		