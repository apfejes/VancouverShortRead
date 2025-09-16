package src.projects.VariationDatabase.Iterators;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;

import java.util.Iterator;
import java.util.LinkedList;
import java.util.NoSuchElementException;

import src.lib.Constants;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.SNP;

/**
 * @version $Revision: 3513 $
 * @author 
 */
public class HGMDIterator implements Iterator<SNP>, SNPIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;

	LinkedList<SNP> buffer = null;


	public HGMDIterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		this.buffer = new LinkedList<SNP>(); 
		if (display_version) {
			LB.Version("VCF Snp Iterator", "$Revision: 3513 $");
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
	 * Clinical variants in HGMD database
	 * 
	 * #HGMD_ID	SYM	CHR	LOCATION	TYPE	ASSEMBLY	rs
		CM980001	A2M	12	9232268	M	GRCh37	rs669
	 * @return SNP object
	 */
	public SNP next() {
		String line = null;
		SNP S = null;
		if (!buffer.isEmpty()) {
			S = buffer.get(0);
			buffer.remove(0);
			return S;
		}
		try {
			// ESCA-JAVA0049: ignore nested depth.
			while ((line = br.readLine()) != null) {
				if (line.startsWith("#")) {
					continue;
				}
				this.linecount++;	

				String[] elements = line.split("\t", -1);				
				if (elements.length < 5) {
					LB.error("HGMD format requires at least 4	tab delimited fields: " + elements.length + " found.");
					LB.die();
				}
				String chromosome	= elements[2];
				if (chromosome.startsWith("chr")) {
					chromosome = chromosome.substring(3);
				}
				int position 		= Integer.valueOf(elements[3]);
				char ref 			= 'N';	
				char obs			= 'N';
				return new SNP(chromosome, position, obs, ref,	-1,	-1,	-1,	-1, -1, -1, -1, -1, -1, -1);
			} 
			if (line == null) {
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

	//just for testing
	public static void main(String arg[]){
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		HGMDIterator bcf = new HGMDIterator(LB, "/projects/alirezak_prj/NBL_analysis/aux_files/clinvar_hgmd.txt");
		for (int i=0; i<10; i++){
			SNP s = bcf.next();
			LB.debug(s.toString() + "\t" + s.get_total_coverage());
		}
		bcf.close(false);
		LB.close();
	}
}

