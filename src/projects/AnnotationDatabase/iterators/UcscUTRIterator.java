package src.projects.AnnotationDatabase.iterators;

import java.util.Vector;

import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;

/**
 * UCSC's UTRs Iterator
 * @author alirezak
 * @version 1.0
 * 
 */

public class UcscUTRIterator implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	private static final int FIELD_NUM = 6;
	
	public UcscUTRIterator   (Log_Buffer logbuffer, String source_file) {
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
	 * >name range=chr:start-end ...
	 * >hg18_knownGene_uc001aaa.2_0 range=chr1:1116-2090 5'pad=0 3'pad=0 strand=+ repeatMasking=none
	 * 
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
			if (line.length < FIELD_NUM) {
				LB.error("bad file format");
				LB.debug(""+line.length);
				LB.die();
			}
			String name = line[0].substring(16); //removes the ">hg18_knownGene_" from the beginning.
			// ESCA-JAVA0076:magic number OK
			String s = line[1].substring(6);//removes "range="
			String [] ss = s.split(":");
			String chr = ss[0];
			if (chr.startsWith("chr")) {
				chr = chr.substring(3);
			} 
			ss = ss[1].split("-");
			
			return (new AnnotationRecord(chr, Integer.valueOf(ss[0]), Integer.valueOf(ss[1]), name, ""));
		}
		return null;
	}
	
	public static void main(String [] args){				//this main is for testing only.
		String input = "/projects/alirezak_prj/annotation_database/UTRs/3PUTR.UCSC.hg18.txt";
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: Ignore adding system out to print stream
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		LB.notice("running");
		UcscUTRIterator  itr = new UcscUTRIterator (LB, input);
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
