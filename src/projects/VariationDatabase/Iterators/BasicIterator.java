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
public class BasicIterator implements Iterator<SNP>, SNPIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;

	LinkedList<SNP> buffer = null;


	public BasicIterator(Log_Buffer logbuffer, String source_file) {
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
	 * basic iterator
	 * 
	 * chromosome	position	reference	observed
	 * 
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
				if (elements.length < 4) {
					LB.error("BASIC format requires at least 4	tab delimited fields: " + elements.length + " found.");
					LB.die();
				}

				String chromosome	= elements[0];
				if (chromosome.startsWith("chr")) {
					chromosome = chromosome.substring(3);
				}
				int position =  -1;
				try{
					position 		= Integer.valueOf(elements[1]);
				} catch (NumberFormatException e){
					LB.error("number formatc exchange at line " + this.linecount + " for " + elements[1]);
					continue;
				}
				char ref 			= elements[2].toUpperCase().charAt(0);	
				char obs			= elements[3].toUpperCase().charAt(0);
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
		BasicIterator bcf = new BasicIterator(LB, "/projects/olenam/hg19_NBL/NBL1.bam.snvmixQ40.p0.99.F.nostrand");
		for (int i=0; i<10; i++){
			SNP s = bcf.next();
			LB.debug(s.toString() + "\t" + s.get_total_coverage());
		}
		bcf.close(false);
		LB.close();
	}
}

