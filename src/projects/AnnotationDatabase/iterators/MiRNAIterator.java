package src.projects.AnnotationDatabase.iterators;

import java.util.Vector;


import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;

/**
 * MIRNA iterator
 * @author alirezak
 * @version 1.0
 * 
 */

public class MiRNAIterator implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	
	public MiRNAIterator (Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		in = new FileIn (LB, source_file, " ", true);
		buffer = new Vector<AnnotationRecord>();
	}
	
	public void remove() { 
	    throw new UnsupportedOperationException(); 
	}
	
	public void close(boolean verbose) {
		this.in.close();
		LB.notice(filename + " closed successfully");	
	}
	
	
	// ESCA-JAVA0277:
	/** format
	 * chr start end id1 id2
	 * 1 20229 20366 hsa-mir-1302-2 MI0006363
	 * @return AnnotationRecord
	 */
	public AnnotationRecord next() {
		if (buffer.size() != 0) {
			AnnotationRecord r = buffer.firstElement();
			buffer.remove(0);
			return r;
			
		}

		String [] line = null;
		//Since a single line can return more than one SNP, check to see if there is anything in the buffer.
		while( (line = in.get_next()) != null){
			if (line.length != 5) {
				LB.error("bad file format");
				LB.die();
			}
			String chr = "";
			if (line [0].startsWith("chr")) {
				chr = line [0].substring(3);
			} else {
				chr = line [0];
			}
			return (new AnnotationRecord(chr, Integer.valueOf(line[1]), Integer.valueOf(line[2]), line[4], line[3]));
		}
		return null;
	}
	
	public static void main(String [] args){				//this main is for testing only.
		String input = "/home/mapper/lymphoma/ucsc/hg18/miRNA/miRNA.parsed.txt";
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: Ignore adding system out to print stream
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		LB.notice("running");
		MiRNAIterator itr = new MiRNAIterator(LB, input);
		IterableIterator<AnnotationRecord> iitr = new IterableIterator<AnnotationRecord>(itr);
		Integer count = 0;
		for (AnnotationRecord j: iitr) {
			if (j == null) {
				break;
			}
			count ++;
			LB.notice(j.toString());
		}
		LB.notice(count.toString());
		LB.die();
	}

	@Override
	public boolean hasNext() {
		if (buffer.size() != 0) {
			return true;
		}
		AnnotationRecord r = next();
		if (r == null) {
			return false;
		} 
		buffer.add(r);
		return true;
	}
}
