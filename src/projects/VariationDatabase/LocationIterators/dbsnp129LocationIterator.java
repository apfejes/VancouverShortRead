package src.projects.VariationDatabase.LocationIterators;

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
import src.projects.VariationDatabase.objects.Location;

/**
 * @version $Revision: 3456 $
 * @author 
 */
public class dbsnp129LocationIterator implements Iterator<Location>, LocationIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	
	private Vector<Location> buffer;
	
	public dbsnp129LocationIterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		if (display_version) {
			LB.Version("dbSNP 129 Location Iterator", "$Revision: 3456 $");
			display_version = false;
		}
		try {
			br = new BufferedReader(new FileReader(filename));
		} catch (FileNotFoundException e) {
			LB.error("Can't find file " + filename);
			LB.die();
		}
		buffer = new Vector<Location>();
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
	
	private static boolean is_valid(String bases) {
		if (bases.length() > 1) {				//skip lines that are deletions
			return false;
		}
		if (bases.equals("-")) {					//skip lines that are insertions
			return false;
		}
		if (!Utilities.isBase(bases.charAt(0))) {
			return false;
		}
		return true;
	}
	
	
	/** 
	 * Read in next line of the SNP file
	 * 
	 * Custom Format parser for Nature Paper Snps
	 *  
	 * Expected format:
	 * 
	 * 
                
	 * rs152567        5       106853843       C/T/-   			//must toss out deletion
	 * rs152533                                              	//must handle blanks				Done
	 * rs162122        19      57609452        G/A				//valid
	 * rs152753        5       14691141        G/A/C			//valid - must handle multiples
	 * rs162122        c6_COX  32605886        G/A				//must be converted to 6_?
	 * rs162122        c6_QBL  32606741        G/A            
	 * rs162123        19      57609438        A/G
	 * rs162125        17      31297532        A/-													Done
	 * rs952   1       38039316        G/ACTG/-                 //must toss out multiples			Done
	 * rs937   17      41268056        C/-/G           			//must handle deletions in any location Done
	 * rs2779  6       72169714        -/A/T					//insertions - toss them away too	Done
	 * rs2763  NT_113902       99916   C/G      				//maps to human unassembled contigs Done 
	 * rs6491  10      105631928       -/AGTGACA/GTGACA       	//large insertions					Done
	 * rs6479  20      32611646        TGTCTGCC/-               //large deletions.					Done
	 * 
	 * 
	 * @return SNP object
	 */
	public Location next() {
		String line = null;
		if (buffer.size() > 0) {
			return buffer.remove(0);
		}
		Vector<Location> ll = new Vector<Location>();
		try {
			while ((line = br.readLine()) != null) {
				if (line.startsWith("Variation")) {			//first line header to be skipped
					continue;
				}
				this.linecount++;	
				String[] elements = line.split("\t");				
				//elements can have 1 to 4 elements.
				if (elements.length < 2) {					//skip lines with nothing on them but an id.
					continue;
				}
				String[] bases = elements[3].split("/");
				if (!is_valid(bases[0]))  {				//skip lines that are deletions/insertions/not valid
					continue;
				}
				char ref 			= bases[0].charAt(0);
				String notes		= elements[0];	
				String chromosome 	= elements[1];
				int position 		= Integer.valueOf(elements[2]);
			
				for (int x = 1; x < bases.length; x++) {
					if (is_valid(bases[x])) {
						ll.add(new Location(chromosome, position, ref, bases[x].charAt(0), notes, null));
					}
				}
				if (ll.size() == 1) {
					return ll.firstElement();
				} else if (ll.size() > 1) {
					Location first_snp = ll.remove(0);
					buffer.addAll(ll);
					return first_snp;
				} 
				
				//else zero - nothing there, so do it again. (return to start of while)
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

		