package src.projects.VariationDatabase.LocationIterators;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;

import java.util.Iterator;
import java.util.LinkedList;
import java.util.NoSuchElementException;

import src.lib.Constants;
import src.lib.Utilities;
import src.lib.Error_handling.UnexpectedCharacterException;
import src.lib.ioInterfaces.Log_Buffer;

import src.projects.VariationDatabase.objects.Location;



/**
 * @version $Revision: 3185 $
 * @author 
 */
public class DarnedIterator implements Iterator<Location>, LocationIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	
	LinkedList<Location> buffer = null;
	
	
	public DarnedIterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		this.buffer = new LinkedList<Location>(); 
		if (display_version) {
			LB.Version("Darned Location Iterator", "$Revision: 3185 $");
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
	 * Expected format:
	 * 
	 * chr	coordinate	strand	inchr	inrna	snp	gene	seqReg	exReg	source	ests	esta	author
	 * 
     * chrX	133680422	-	A	I		MIR503	E	3	brain	0	3	18684997
     * chrX	135923194	-	A	I			O		tongue, tumor tissue	0	0	15342557
     * chrX	135924259	-	A	I	rs1133872		O		tongue, tumor tissue	0	0	15258596:15342557
     * chrX	135924267	-	A	I	rs3209090		O		tongue, tumor tissue	0	0	15258596:15342557
     * chrX	135924275	-	A	I	rs3180319		O		tongue, tumor tissue	0	0	15258596:15342557
     * chrX	135924293	-	A	I	rs3180318		O		tongue, tumor tissue	0	0	15258596:15342557
     * chrX	135924338	-	A	I			O		tongue, tumor tissue	0	0	15258596:15342557
     * chrX	135924351	-	A	I	rs3209089		O			0	0	15258596
     * chrX	135928179	-	A	I			O			0	0	15258596
     * chrX	100265391	-	A	I	rs3207291	TRMT2B	E	3	brain, anaplastic oligodendroglioma with 1p/19q loss;lymph 
     * 															node;placenta, choriocarcinoma	1	1	15342557
     * chrX	100265393	-	A	I	rs3207290	TRMT2B	E	3	brain, anaplastic oligodendroglioma with 1p/19q loss;
     * 															endometrium;lymph node;placenta, choriocarcinoma	0
	 * 
	 * 
	 * @return Location object
	 */
	public Location next() {
		String line = null;
		Location L = null;
		if (!buffer.isEmpty()) {
			L = buffer.get(0);
			buffer.remove(0);
			this.linecount++;
			return L;
		}
		//TODO: use the above format to write iterator.
		try {
			while ((line = br.readLine()) != null) {
				while (line.startsWith("#") || line.startsWith("chr\tcoordinate")) {		// skip lines marked as comments
					line = br.readLine();
				}			
				String[] elements = line.split("\t", -1);				
				String chromosome	= elements[0];
				if (chromosome.startsWith("chr")) {
					chromosome = chromosome.substring(3);
				}
				int position 		= Integer.valueOf(elements[1]);
				boolean direction 	= ((elements[2].charAt(0) == '-') ? false : true);
				char ref 			= elements[3].charAt(0);
				char alt_obs		= 'G'; 						//I isn't helpful, but is always given.   elements[4].charAt(0);  
				String id			= elements[5]; 
				String comment 		= elements[9];
				
				
				if (!direction) {
					try {			
						char t = Utilities.reverseCompliment(ref);
						char u =  Utilities.reverseCompliment(alt_obs);
						ref = t;
						alt_obs = u;
					} catch (UnexpectedCharacterException uce) {
						LB.warning("Tried to get rev.compl. for chars " + ref + " and " + alt_obs);
					}
				}
				L = new Location(chromosome, position, ref, alt_obs, comment, 
						(elements[5].equalsIgnoreCase("") ? null : id));
				return L;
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

	
	
}

		