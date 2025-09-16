package src.lib.ioInterfaces;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;

import java.util.Iterator;
import java.util.NoSuchElementException;
import java.util.StringTokenizer;

import src.lib.Constants;
import src.lib.objects.SNPLine;

/**
 * @version $Revision: 2530 $
 * @author 
 */
public class SnpIterator implements Iterator<SNPLine> {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;

	public SnpIterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		if (display_version) {
			LB.Version("SnpIterator", "$Revision: 2530 $");
			display_version = false;
		}
		try {
			br = new BufferedReader(new FileReader(source_file));
		} catch (FileNotFoundException e) {
			LB.error("Can't find file " + source_file);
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
	
	public void close() {
		try {
			this.br.close();
		} catch (IOException io) {
			LB.warning("Could not close file");
			LB.warning("Message thrown by Java environment (may be null):" + io.getMessage());
		}
	}
	
	
	/** 
	 * Read in next line of the SNP file
	 * @return SNP object
	 */
	public SNPLine next() {
		String line = null;
		SNPLine S = new SNPLine();
		try {
			if ((line = br.readLine()) != null) {
				this.linecount++;	
				StringTokenizer st = new StringTokenizer(line, ",");
				if (st.countTokens() < 6 ) {
					LB.warning(line);
				}
				S.set_Chromosome( st.nextToken() );	
				S.set_position  ( Integer.valueOf(st.nextToken()) );
				S.set_observed  ( Integer.valueOf(st.nextToken()) );
				S.set_coverage  ( Integer.valueOf(st.nextToken()) );
				S.set_newbase   ( st.nextToken().charAt(0) );
				S.set_type      ( st.nextToken() );
			} else {
				throw new NoSuchElementException("Could not get any more reads.");
			}
		} catch (IOException io) {
			LB.error("Error occured on line " + this.linecount);
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		}
		return S;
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

		