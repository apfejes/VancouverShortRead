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
import src.projects.VariationDatabase.objects.SV;

/**
 * @version $Revision: 3496 $
 * @author 
 */
public class MAFIterator implements Iterator<SV>, SVIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	Vector<SV> buffer;
	
	public MAFIterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		if (display_version) {
			LB.Version("MAF Snp Iterator", "$Revision: 3496 $");
			display_version = false;
		}
		try {
			br = new BufferedReader(new FileReader(filename));
		} catch (FileNotFoundException e) {
			LB.error("Can't find file " + filename);
			LB.die();
		}
		buffer = new Vector<SV>();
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
	 * Read in next line of the MAF file
	 * 
	 * for insertion, the coordinate would mean the last base position before
	 * the insertion, so an insertion at chr12:47716540 would mean the inserted
	 * bases insert after the base at chr12:47716540. for deletion, the
	 * coordinate represents the start base of the base(s) that is actually
	 * deleted, so a deletion at chr12:47716540 means the base at chr12:47716540
	 * is the first base deleted. And yes, the position reported always refers
	 * to the positive strand from our pipeline.
	 * 
	 * Expected format: ins chr12:47716540 TTT, del chr12:47728829 AG
	 * 
	 * @return SNP object
	 */
	public SV next() {
		String line = null;
		Vector<SV> S =  new Vector<SV>();
		if (buffer.size() > 0) {
			return buffer.remove(0);
		}
		try {
			if ((line = br.readLine()) != null) {
				this.linecount++;	
				
				String[] elements = line.split("\t");				
				if (elements.length < 9) {
					LB.error("Lack of fields in SNP file provided");
					LB.die();
				}
		//		String[] tmp = elements[0].split(":");
		//		String chromosome 	= tmp[0];
		//		if (chromosome.startsWith("chr")) {
		//			chromosome = chromosome.substring(3);
		//		}
		//		int position 		= Integer.valueOf(tmp[1]);
				char ref 			= elements[1].toUpperCase().charAt(0);		
				char obs			= elements[2].toUpperCase().charAt(0);
				
				if (ref == '*' || ref == obs || ref == 'N' || ref == 'M' || ref == 'R') {
					return next();
				}
				
		//		int qual			= Integer.valueOf(elements[3]);
		//		int depth			= Integer.valueOf(elements[4]);
		//		float hits			= Float.valueOf(elements[5]);
				//int maxq			= Integer.valueOf(elements[6]);
				//int min_q			= Integer.valueOf(elements[7]);
		//		String heterozy		= elements[8];

				char[] snps = Utilities.non_canonical_expansion(obs);
				for (char o : snps) {
					if (o != ref) {
						//S.add(new SV());
					}
				}
			} else {
				throw new NoSuchElementException("Could not get any more reads.");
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
		if (S.size() > 1) {
			SV first_snp = S.remove(0);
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

		