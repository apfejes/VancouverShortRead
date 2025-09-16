package src.lib.ioInterfaces;

import java.io.BufferedReader;
import java.io.FileInputStream;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;
import java.io.InputStreamReader;

import java.util.NoSuchElementException;
import java.util.zip.GZIPInputStream;

import src.lib.Constants;
import src.lib.Error_handling.UnexpectedResultException;
import src.lib.objects.AlignedRead;


/**
 * @version $Revision: 2933 $
 * @author 
 *
 */
//public class BedIterator implements AlignedReadsIterator, Iterator<BEDLine> {
public class BedIterator implements AlignedReadsIterator {
	private static boolean display_version = true;
	
	BufferedReader br = null;
	int linecount = 0;
	private final Log_Buffer LB;
	final int max_PET_len;
	int number_filtered;
	


	public BedIterator(Log_Buffer log_file, String source_file, int max_PET_len) {
		LB = log_file;
		if (display_version) {
			LB.Version("BedIterator", "$Revision: 2933 $");
			display_version = false;
		}
		this.max_PET_len = max_PET_len;
		this.number_filtered = 0;
		try {
			if (source_file.equals("PIPE")){
				br = new BufferedReader(new InputStreamReader(System.in));
			}
			else if (source_file.endsWith(".gz")) {
				br = new BufferedReader(new InputStreamReader(
						new GZIPInputStream(new FileInputStream(source_file))));
			} else {
				br = new BufferedReader(new FileReader(source_file));
			}
		} catch (FileNotFoundException e) {
			LB.error("Can't open file " + source_file);
			LB.die();
		} catch (IOException io) {
			LB.error("Error processing gzipped bed file " + source_file);
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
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
	
    /**
     */
	public void close(boolean verbose) {
		try {
			this.br.close();
		} catch (IOException io) {
			LB.warning("Could not close Bed file");
			LB.warning("Message thrown by Java environment (may be null):" + io.getMessage());
		}
		if (verbose) {
			LB.notice("Processed " + this.linecount + " records");
			LB.notice("Lines filtered:" + this.number_filtered);
		}
	}

	/** 
	 * Read in next line of the SNP file
	 * @return SNP object
	 */
	public AlignedRead next() {
		String line = null;
		try {
			while ((line = br.readLine()) != null) {
				while (line.startsWith("track")) {  			//skipping over header lines.
					line = br.readLine();
				}
				this.linecount++;	
				String[] fields = line.split("\t");
				final int fields_count = fields.length;
				if (fields.length < 3 ) {
					LB.warning("Not enough fields: " + line);
				}
				int alignStart 	= Integer.valueOf(fields[1]);
				int alignEnd 	= Integer.valueOf(fields[2]);
				if (this.max_PET_len > 0 && (alignEnd -alignStart) > this.max_PET_len) {
					this.number_filtered++;
					continue;
				}	
				AlignedRead A = null;
				try {	
					 A = new AlignedRead(
						(fields_count > 5) ? fields[5].charAt(0) : '+',			/* direction */
						null,									/*name*/
						null,									/*sequence*/
						0,										/*score*/
						0,										/*seqStart*/
						0,										/*seqEnd*/
						null, 									/*alignName*/
						fields[0],								/* chromosome */
						alignStart,								/* alignStart */
						alignEnd,								/*alignEnd*/
						0,										/*percent*/
						0,										/*P*/
						(fields_count > 3) ? fields[3] : null,	/*alignseq ->   type for bed*/
						0,										/*mismatches*/
						-alignStart,							/*sort_score*/
						0,										/*queryLength*/
						0,										/*alignLength*/
						0,										/*contigStart*/
						0,										/*contigEnd*/
						(fields_count > 4) ? Integer.valueOf(fields[4]) : -1,		/*identity --> colour for bed*/
						null,									/*Match*/
						0,										/*matches_noError*/
						0,										/*matches_1error*/
						0,										/*matches_2error*/
						null,									/*N_reads*/
						null,									/*error1*/
						null,									/*error2*/    
						null);									/*quality*/
				} catch (UnexpectedResultException URE) {
					LB.error("Line " + linecount + " has an invalid read:");
					LB.error(URE.getMessage());
				}
				return A;
			}
			throw new NoSuchElementException("Tried to get next token, received a null");
		} catch (IOException io) {
			LB.error("Error occured on line " + this.linecount);
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		}
		return null;
	}

	public boolean hasNext() {
		try {
			return br.ready();
		} catch (IOException io){
			LB.error("Could not determine status of BedIterator");
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		}
		return false;
	}
	
	
	
	/**
	 * Return the number of filtered read while iterating.
	 * @return 0 in every case
	 */
	public int get_NumberFilteredRead() {
		return this.number_filtered;
	}
	
	/**
	 * Added on feb 2nd by T. Cezard
     * TODO need to be verified
     * @return 
	 */
	public boolean reset() {
		try {
			br.reset();
			return true;
		} catch (IOException ioe) {
			LB.error("Could not reset input file for read buffer.");
			return false;
		}
	}
	
	/**
	 * This function is not supported for this iterator.
	 */
	public void apply_filters(String f) {
		throw new UnsupportedOperationException();
	}

}

		