package src.projects.AnnotationDatabase.iterators;

import java.util.Vector;


import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;

/**
 * ECR promoter iterator.
 * @author alirezak
 * @version 1.0
 * 
 */

public class ECRPromoterIterator implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	
	public ECRPromoterIterator(Log_Buffer logbuffer, String source_file) {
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
	/**
	 * @return next AnnotationRecord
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
			if (!line[0].startsWith(">")) {
				continue;
			}
			String [] sa = line[3].split(":");
			String chr = null;
			if (sa[0].startsWith("chr")) {
				chr = sa[0].substring(3);
			} else {
				chr = sa[0];
			}
			sa = sa[1].split("-"); //get the coordinates
			String desc = "";
			for (int i=5; i < line.length; i++) {
				if (desc.length() == 0) {
					desc = line[i];
				} else {
					desc += "\t" + line[i];
				}
			}
			// ESCA-JAVA0076:
			desc = desc.substring(0, desc.length() < 500 ? desc.length():500);
			return new AnnotationRecord(chr, Integer.valueOf(sa[0]), Integer.valueOf(sa[1]), line[1], desc);
		}
		return null;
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

	public static void main(String [] args){				//this main is for testing only.
		String input = "/projects/alirezak_prj/annotation_database/ECRbase/promoters.hg18.knownGene.txt";
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: Ignore adding system out to print stream
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		LB.notice("running");
		ECRPromoterIterator itr = new ECRPromoterIterator(LB, input);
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

}
