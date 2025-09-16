package src.projects.VariationDatabase.LocationIterators;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;

import java.util.Iterator;
import java.util.NoSuchElementException;

import src.lib.Constants;
import src.lib.Utilities;
import src.lib.Error_handling.GenericProcessingException;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.objects.Location;

/**
 * @version $Revision: 3451 $
 * @author 
 */
public class CSVLocationIterator implements Iterator<Location>, LocationIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	
	public CSVLocationIterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		if (display_version) {
			LB.Version("CSVLocationIterator", "$Revision: 3451 $");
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
	 * Custom Format parser for Nature Paper Snps
	 *  
	 * Expected format:
	 * 
	 * Chromosome	Position	Reference	Variant	Zygosity	Context
	 * 1	921995	C	T	het	AGGGGGCACCCCACATCTGGG
	 * 1	1041697	C	A	hom	TAGCGTTCCGCCGGTTTAGGC
	 * 1	1065911	A	T	het	GAACCGGGGGACCTGGGTCCT
	 * 1	1281679	G	T	het	GTGGGCCCCCGAGGGCCCTGG
	 * 1	1363778	A	T	hom	TCAGAGGGCTATGTGGGGCTT
	 * 2    2623438 C   Y   het TCAGAGGGCTATGTGGGGCTT
	 * 
	 * 
	 * @return SNP object
	 */
	public Location next() {
		String line = null;
		try {
			if ((line = br.readLine()) != null) {
				if (line.startsWith("Chromosome")) {
					return next();
				}
				this.linecount++;	
				String[] elements = line.split("\t");				
				if (elements.length < 6) {
					LB.error("Lack of fields in SNP file provided");
				}
				String chromosome 	= elements[0];				
				int position 		= Integer.valueOf(elements[1]);
				char ref			= elements[2].charAt(0);
				char alt			= elements[3].charAt(0);
				String homozygous	= elements[4];	
				String notes		= elements[5];	
				
				if (!Utilities.isBase(alt)) {
					try {
						alt	= Utilities.non_canonical_subtract(alt, ref);
					} catch (GenericProcessingException e) {
						LB.error("non canonical subtraction failed: " + alt + " - " + ref);
					}
				} 				
				//create Location
				Location S = new Location(chromosome, position, ref, alt, notes + " - " + homozygous, null);
			
				//break out of loop and return something if there is something to reaturn.
				return S;
			} 
			throw new NoSuchElementException("Could not get any more reads.");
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
			LB.error("Could not determine status of SNPIterator");
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		}
		return false;
	}

}

		