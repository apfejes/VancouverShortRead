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
 * @version $Revision: 3722 $
 * @author 
 */
public class SNVMixSNPIterator implements Iterator<SNP>, SNPIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	Vector<SNP> buffer;
	
	
	
	public SNVMixSNPIterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		if (display_version) {
			LB.Version("SNVMix SNP Iterator", "$Revision: 3722 $");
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
	 * chr10:284953	A	G	A:0,G:25,0.0000000000,0.0000000231,0.9999999769,3
	 * chr10:449940	G	A	G:0,A:3,0.0000002252,0.0851696349,0.9148301399,3
	 * chr10:846325	C	G	C:0,G:38,0.0000000000,0.0000000000,1.0000000000,3
	 * chr10:846918	A	T	A:0,T:33,0.0000000000,0.0000000001,0.9999999999,3
	 * chr10:848394	C	T	C:0,T:16,0.0000000000,0.0000116432,0.9999883568,3
	 * 
	 * The columns are as follows:
	 * 
	 * chromosome:position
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
				String[] tmp = elements[0].split(":");
				String chromosome 	= tmp[0];
				if (chromosome.startsWith("chr")) {
					chromosome = chromosome.substring(3);
				}

                boolean combined_col = (tmp.length == 2);             
                int position         = combined_col ? Integer.valueOf(tmp[1]) : Integer.valueOf(elements[1]);
                char ref             = elements[combined_col ? 1 : 2].charAt(0);
                char alt             = elements[combined_col ? 2 : 3].charAt(0);
				
				if (ref == '*' || ref == alt || ref == 'N' || ref == 'M' || ref == 'R') {
					return next();
				}
				
				String[] remaining      = elements[combined_col ? 3 : 4].split(",");
				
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

		