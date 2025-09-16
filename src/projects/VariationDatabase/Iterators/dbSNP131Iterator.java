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
import src.lib.Error_handling.UnexpectedCharacterException;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.SNP;

/**
 * @version $Revision: 3428 $
 * @author 
 */
public class dbSNP131Iterator implements Iterator<SNP>, SNPIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	Vector<SNP> buffer;
	
	public dbSNP131Iterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		if (display_version) {
			LB.Version("dbSNP 130 Snp Iterator", "$Revision: 3428 $");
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
	
	//ESCA-JAVA0144: Ignore long lines - that's the file format.
	/** 
	 * Read in next line of the SNP file
	 * 
	 * File: /home/mapper/lymphoma/ucsc/hg18/snp/snps.parsed.txt
	 * 
	 * 
	 * Expected format: (fields after [11] have been trimmed.)
	 * ???		chr     position 									ref     strand  ref     alt	   misc
	 * 696     chr1    14645508        14645509        rs59620078      0       +       A       A       -/ATTTATT  genomic	in-del
	 * 820     chr1    30911034        30911035        rs596200        0       +       A       A       A/T     genomic single  
	 * 1373    chr1    103402452       103402452       rs59620080      0       +       -       -       -/A     genomic insertion
	 * 1484    chr1    117893370       117893371       rs59620057      0       +       T       T       C/T     genomic single
	 * 2001    chr1    185713118       185713119       rs59620020      0       +       T       T       G/T     genomic single
	 * 2027    chr1    189082406       189082407       rs59620075      0       +       A       A       -/A     genomic deletion
	 * 843     chr10   33899207        33899208        rs59620059      0       +       A       A       A/C     genomic single
	 * 1228    chr10   84391360        84391360        rs59620029      0       +       -       -       -/T     genomic insertion
	 * 1241    chr10   86107540        86107541        rs59620034      0       +       T       T       C/T     genomic single
	 * 744     chr11   20958560        20958561        rs59620090      0       +       T       T       -/T     genomic deletion
	 * [0]		[1]		[2]				[3]					[4]		  [5]	  [6]	  [7]	  [8]		[9]		[10]	[11]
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
			while ((line = br.readLine()) != null) {
				this.linecount++;	
				String[] elements = line.split(" ");				
				if (elements.length < 7) {
					LB.error("Lack of fields in SNP file provided");
				}

				String chromosome 	= elements[1];				
				int position1 		= Integer.valueOf(elements[2]);
				int position2 		= Integer.valueOf(elements[3]);
			//	String misc			= elements[3]; //snp id - unused
				boolean strand		= (elements[6].charAt(0) == '+') ? true : false;
				String alleles		= elements[9];
				String canonical	= elements[8];
				//String junk 		= elements[7];
			
				char canon = ' ';
				
				/*move on to next if this is longer than a single base*/
				if (position2 - position1 > 1) {
					continue;
				}
			
				/*move on to next if this is a deletion*/
				if (canonical.charAt(0) == '-' || alleles.charAt(0) == '-' || alleles.charAt(0) == '(') {
					continue;
				}
				/*move on to next if this is an haplotype block*/ 
				if (canonical.length() > 1 ) {
					continue;
				}
			
				/*break up alleles*/
				String[] alts = alleles.split("/");
				
				/*move on if there is no real annotation, eg. "toolong"*/
				if (alts.length == 1) {
					continue;
				}
				// ESCA-JAVA0049:  Nested block - can't help it, since I need two overlapping try loops.
				if (! strand) { 		//negative strand
					for (int x = 0 ; x < alts.length; ++x ) {
						try {
							alts[x] = Utilities.reverseCompliment(alts[x]);
						} catch (UnexpectedCharacterException uce) {
							LB.error(uce.getMessage());
							LB.error(line);
						}
					}
				}
				//create SNPs
				for (String alt : alts) {
					if (alt.length() == 1 && alt.charAt(0) != canon) {
						S.add(new SNP(chromosome, position1 + 1, alt.charAt(0), canon, -1, -1,
							-1, -1, -1d, -1, -1, -1, -1, -1));
					}
				}
				//break out of loop and return something if there is something to reaturn.
				if (S.size() > 1) {
					SNP first_snp = S.remove(0);
					buffer.addAll(S);
					return first_snp;
				} else if (S.size() == 1) {
					return S.firstElement();
				}
			} 
			throw new NoSuchElementException("Could not get any more reads.");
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

		