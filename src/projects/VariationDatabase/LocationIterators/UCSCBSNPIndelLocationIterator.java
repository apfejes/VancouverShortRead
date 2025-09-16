package src.projects.VariationDatabase.LocationIterators;
import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;

import java.util.Iterator;
import java.util.Vector;

import src.lib.Constants;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;
import src.projects.VariationDatabase.Iterators.IndelIterator;


/**
 * @version $Revision: 3296 $
 * @author 
 */
public class UCSCBSNPIndelLocationIterator implements Iterator<Indel>, IndelIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	private static final int SIX = 6;
	
	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	
	private Vector<Indel> buffer;
	
	public UCSCBSNPIndelLocationIterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		if (display_version) {
			LB.Version("dbSNP 129 Indel Location Iterator", "$Revision: 3296 $");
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
	
	// ESCA-JAVA0277: does not throw no such element exception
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
	 * rs937   17      41268056        C/-/G           			//must handle deletions in any Indel Done
	 * rs2779  6       72169714        -/A/T					//insertions - toss them away too	Done
	 * rs2763  NT_113902       99916   C/G      				//maps to human unassembled contigs Done 
	 * rs6491  10      105631928       -/AGTGACA/GTGACA       	//large insertions					Done
	 * rs6479  20      32611646        TGTCTGCC/-               //large deletions.					Done
	 * 

	 * 
	 * @return in object
	 */
	public Indel next() {
		String line = null;
		if (buffer.size() > 0) {
			return buffer.remove(0);
		}
		Vector<Indel> ll = new Vector<Indel>();
		try {
			while ((line = br.readLine()) != null) {
				if (line.startsWith("Variation") || line.startsWith("#")) { 			// first line header to be skipped
					continue;
				}
				this.linecount++;
				String[] elements = line.split("\t"); 			// elements can have 1 to 4 elements
				if (elements.length < 18) { 					// skip lines with nothing on them but an id.
					continue;
				}
				if (elements[11].equals("single")) {			// this is an snp
					continue;
				}
				String ref = elements[7];
				String chromosome = elements[1];
				if (chromosome.startsWith("chr")) {
					chromosome = chromosome.substring(3);
				}
				int startPos = Integer.valueOf(elements[2]);
				int endPos = Integer.valueOf(elements[3]);

				String[] alleles = elements[9].split("/");

				// ESCA-JAVA0049: ignore nesting
				if (ref.equals("-")) {		 
					//insertion
					for (String al : alleles) {
						if (al.equals("-")) {
							continue;
						}
						if (elements[SIX].contains("-")) {
							if (!al.contains("(")) { 			// if it is not a (LARGEDELETE) or (LARGEINSERT)
								al = reverseComplement(al);
							}
						}
						ll.add(new Indel(chromosome, startPos, al.length(), startPos, endPos, al,
								elements[4], 0, 0, 0, Indel.INSERT, -1, -1));  //fill in blank fields, dbsnp does 
																		   //not gives supporting information.
					}
				} else {
					/* if reference is not empty it means that it is deleted and
					 * possibly replaced by other alleles if they are not empty	 */
					boolean replaceTag = false; 				// if there will be any observed allele
					for (String al : alleles) {					// other than the reference then it is a replace event
						if (al.equals("-")) {
							continue;
						}
						if (al.contains("(")) {
							continue;
						}
						if (elements[SIX].contains("-")) { 		// the alleles are in the negative strands
							al = reverseComplement(al);
						}
						if (al.contentEquals(ref)) {
							continue;
						}
						replaceTag = true;
						ll.add(new Indel(chromosome, startPos, al.length(),
								startPos, endPos, al,		//blank fields assigned zero:
								elements[4], 0, 0, 0, Indel.INSERT, -1, true, -1, -1, -1, -1, -1));	
												//dbsnp does not give supporting information.
					}

					ll.add(new Indel(chromosome, startPos + 1, ref.length(),
							startPos + 1, endPos, null,		//blank fields assigned zero:
							elements[4], 0, 0, 0, Indel.DELETE, -1, replaceTag, -1, -1, -1, -1, -1));
												//dbsnp does not give supporting information.
				}
				if (ll.size() == 1) {
					return ll.firstElement();
				} else if (ll.size() > 1) {
					Indel first_snp = ll.remove(0);
					buffer.addAll(ll);
					return first_snp;
				}

				// else zero - nothing there, so do it again. (return to start of while)
			}
			// throw new NoSuchElementException("Could not get any more reads.");
		} catch (IOException io) {
			LB.error("Error occured on line " + this.linecount);
			LB.error("Message thrown by Java environment (may be null):"
					+ io.getMessage());
			LB.die();
		}
		return null;
	}
	
	private static char reverse(char c) {
		if (c == 'a') {
			return 't';
		}
		if (c == 'c') {
			return 'g';
		}
		if (c == 'g') {
			return 'c';
		}
		if (c == 't') {
			return 'a';
		}
		if (c == 'A') {
			return 'T';
		}
		if (c == 'C') {
			return 'G';
		}
		if (c == 'G') {
			return 'C';
		}
		if (c == 'T') {
			return 'A';
		}
		return c;
	}
	
	private static String reverseComplement(String al) {
		String rc="";
		for(char c : al.toCharArray()){
			rc = reverse(c) + rc;
		}
		return rc;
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

		