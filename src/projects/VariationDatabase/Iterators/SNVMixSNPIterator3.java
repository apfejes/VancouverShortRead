package src.projects.VariationDatabase.Iterators;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;

import java.util.Iterator;
import java.util.NoSuchElementException;
import java.util.Vector;

import src.lib.Constants;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.SNP;

/**
 * @version $Revision: 3496 $
 * @author 
 */
public class SNVMixSNPIterator3 implements Iterator<SNP>, SNPIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	Vector<SNP> buffer;
	
	
	
	public SNVMixSNPIterator3(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		if (display_version) {
			LB.Version("SNVMix SNP Iterator", "$Revision: 3496 $");
			display_version = false;
		}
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
	 * #position       ref  called_base    information
	 * 
	 * 1       852875  C       T       C:2,T:6,0.0000000110,0.9988581777,0.0011418113,2        1 1     2 4     4 2     0       2 6     0 0     0 0     0 0     0 0     6       [0,2,0,6,0]     [0,2,0,6,0]
	 * 1       854978  A       C       A:4,C:4,0.0000339128,0.9999660816,0.0000000056,2        1 3     2 2     2 2     0       4 4     0 0     0 0     0 0     0 0     4       [4,4,0,0,0]     [4,4,0,0,0]
	 * 1       855075  C       G       C:5,G:4,0.0000264847,0.9999734672,0.0000000481,2        1 4     2 2     3 1     0       5 4     0 0     0 0     0 0     0 0     3       [0,5,4,0,0]     [0,5,4,0,0]

	 * The columns are as follows:
	 * 
	 * chromosome	position
	 * reference base
	 * mutant/non-reference base
	 * comma-separated summary, which comprises: 
	 * 		refbase:num_refreads_used,
	 * 		nonrefbase:num_nonrefreads_used,
	 * 		p(AA),p(AB),p(BB),maxp_position
	 * 
	 * 
	 * @return SNP object
	 */
	// ESCA-JAVA0049:
	public SNP next() {
		
		String line = null;
		//Since a single line can return more than one SNP, check to see if there is anything in the buffer.
		try {
			while ((line = br.readLine()) != null) {
				if (line.startsWith("#")) {
					continue;
				}
				this.linecount++;	
				String[] elements = line.split("\t");				
				if (elements.length < 4) {
					LB.error("Lack of fields in SNP file provided");
					LB.die();
				}
				String chromosome 	= elements[0];
				if (chromosome.startsWith("chr")) {
					chromosome = chromosome.substring(3);
				}
				int position 		= Integer.valueOf(elements[1]);
				char ref 			= elements[2].toUpperCase().charAt(0);		
				char alt			= elements[3].toUpperCase().charAt(0);
				
				if (ref == '*' || ref == alt || ref == 'N' || ref == 'M' || ref == 'R') {
					return next();
				}
				
				String[] remaining	= elements[4].split(",");
				
				String[] ref_data	= remaining[0].split(":");
				int ref_cov			= Integer.valueOf(ref_data[1]);                 	            				
				String[] alt_data 	= remaining[1].split(":");
				int alt_cov			= Integer.valueOf(alt_data[1]);
				int depth			= ref_cov + alt_cov;
				double pAA 			= Double.valueOf(remaining[2]);
				double pAB			= Double.valueOf(remaining[3]);
				double pBB			= Double.valueOf(remaining[4]);
				int het = -1;						
				if (pAB > pAA && pAB > pBB) {			//if p(ab) is most likely, it's heterozygous
					het = 1;
				}
				if (pBB > pAB && pBB > pAA) {			//if p(bb) is most likely it's homozygous snv.
					het = 0;
				}										//if neither, then uncalled!
				
				//if the read is "junction only", then we'll just abandon it. (two ways it can say it..)
				//int qual			= there is no quality score for these snp calls
				//LB.debug("Adding SNP: " + chromosome + "\t" + position + "\t" + o + "\t" + ref 
				//   + "\t" + counts[Utilities.getIndexForBase(o)] + "\t" + ref_coverage + "\t" + depth);
				return new SNP(chromosome, position, alt, ref, alt_cov, ref_cov, depth, -1, 0, het, -1, -1, -1, -1);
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

}

		