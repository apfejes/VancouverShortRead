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
public class GffIterator implements AlignedReadsIterator {
	private static boolean display_version = true;
	
	BufferedReader br = null;
	int linecount = 0;
	private final Log_Buffer LB;
	final int max_PET_len;
	int number_filtered;


	public GffIterator(Log_Buffer log_file, String source_file, int max_PET_len) {
		LB = log_file;
		if (display_version) {
			LB.Version("GFFIterator", "$Revision: 2933 $");
			display_version = false;
		}
		this.max_PET_len = max_PET_len;
		this.number_filtered = 0;
		try {
			if (source_file.endsWith(".gz")) {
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
     * 
     */
	public void close(boolean verbose) {
		try {
			this.br.close();
		} catch (IOException io) {
			LB.warning("Could not close Eland Ext. file");
			LB.warning("Message thrown by Java environment (may be null):" + io.getMessage());
		}
		if (verbose) {
			LB.notice("Processed " + this.linecount + " records");
		}
	}

	/**
	 * 1. seqname - The name of the sequence. Must be a chromosome or scaffold.
	 * 
	 * 2. source - The program that generated this feature.
	 * 
	 * 3. feature - The name of this type of feature. Some examples of standard
	 * feature types are "CDS", "start_codon", "stop_codon", and "exon".
	 * 
	 * 4. start - The starting position of the feature in the sequence. The
	 * first base is numbered 1.
	 * 
	 * 5. end - The ending position of the feature (inclusive).
	 * 
	 * 6. score - A score between 0 and 1000. If the track line useScore
	 * attribute is set to 1 for this annotation data set, the score value will
	 * determine the level of gray in which this feature is displayed (higher
	 * numbers = darker gray). If there is no score value, enter ".".
	 * 
	 * 7. strand - Valid entries include '+', '-', or '.' (for don't know/don't
	 * care).
	 * 
	 * 8. frame - If the feature is a coding exon, frame should be a number
	 * between 0-2 that represents the reading frame of the first base. If the
	 * feature is not a coding exon, the value should be '.'.
	 * 
	 * 9. group - All lines with the same group are linked together into a
	 * single item.
	 */
	 
	
	
	/** 
	 * Read in next line of the GFF file
	 * @return SNP object
	 */
	public AlignedRead next() {
		String line = null;
		try {
			while ((line = br.readLine()) != null) {
				while (line.startsWith("track") || line.startsWith("#")) { //skipping over header lines. 
					line = br.readLine();
					if (null == line) {
						throw new NoSuchElementException("Could not get any more reads.");
					}
				}
				
				this.linecount++;	
				String[] fields = line.split("\t");
				final int fields_count = fields.length;
				if (fields.length < 9 ) {
					LB.warning("Not enough fields: " + line);
				}
				int alignStart 	= Integer.valueOf(fields[3]);
				int alignEnd 	= Integer.valueOf(fields[4]);
				if (this.max_PET_len > 0 && (alignEnd -alignStart) > this.max_PET_len) {
					this.number_filtered++;
					continue;
				}		
				int score = (fields[5].equals(".")) ? 0 : Integer.valueOf(fields[5]);
				// ESCA-JAVA0076:  it's the 7th field. I'm not making an extra variable for it.
				int frame = (fields[7].equals(".")) ? 0 : Integer.valueOf(fields[7]);
					
				AlignedRead A = null;
					try {
						A = new AlignedRead(
						(fields[6].equals("-")) ? '-' : '+',	/* direction */
						fields[1],								/*name -> program generating this feature*/
						null,									/*sequence*/
						score,									/*score*/
						0,										/*seqStart*/
						0,										/*seqEnd*/
						fields[2],								/*alignName -> type of feature*/
						fields[0],								/* chromosome */
						alignStart,								/* alignStart */
						alignEnd,								/*alignEnd*/
						0,										/*percent*/
						0,										/*P*/
						(fields_count > 3) ? fields[3] : null,	/*alignseq  ->   type for bed*/
						0,										/*mismatches*/
						-alignStart,							/*sort_score*/
						0,										/*queryLength*/
						0,										/*alignLength*/
						frame,									/*contigStart -> frame*/
						0,										/*contigEnd*/
						(fields_count > 4) ? Integer.valueOf(fields[4]) : -1,		/*identity --> colour for bed*/
						null,									/*Match*/
						0,										/*matches_noError*/
						0,										/*matches_1error*/
						0,										/*matches_2error*/
						fields[8],								/*N_reads -> group*/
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
			LB.error("Could not determine status of GFFIterator");
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		}
		return false;
	}
	
	
	
	/**
     * TODO need to be verified
     * 
	 * Return the number of filtered read while iterating.
	 * TODO change this function if the Iterator start filtering
	 * @return 0 in every case
	 */
	public int get_NumberFilteredRead() {
		return this.number_filtered;
	}
	
	/**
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

		