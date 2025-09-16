package src.projects.AnnotationDatabase.iterators;

import java.util.Vector;

import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;

/**
 * ECR Transcription Factor Binding Site iterator
 * @author alirezak
 * @version 1.0
 * 
 */

public class ECRTFBindingSites implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	
	public ECRTFBindingSites(Log_Buffer logbuffer, String source_file) {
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
	public AnnotationRecord next() {
		if (buffer.size() != 0) {
			AnnotationRecord r = buffer.firstElement();
			buffer.remove(0);
			return r;
			
		}

		String [] line = null;
		int i = 0;
		while( true ){
			i++;
			if(line == null) {
				if ((line = in.get_next())== null) {
					break;
				}
			}
			if (!line[0].startsWith(">")) {
				LB.error("bad file format");
				LB.die();
			}
			String [] sa = line[1].split(":");
			String chr = null;
			if (sa[0].startsWith("chr")) {
				chr = sa[0].substring(3);
			} else {
				chr = sa[0];
			}
			sa = sa[1].split("-"); //get the coordinates
			int start = Integer.valueOf(sa[0]);
			int end = Integer.valueOf(sa[1]);
			String desc = null;
			while( ((line = in.get_next()) != null) ){
				if (line[0].startsWith(">")){
					break;
				}
				String tfName = line[0].trim();
				String [] tfs = tfName.split(" ");
				if (desc == null) {
					desc = tfs[0];
				} else {
					desc += "\t" + tfs[0];
				}
			}
			if (desc != null) {
				// ESCA-JAVA0076:
				desc = desc.substring(0, desc.length() < 1000 ? desc.length():1000);
			} else {
				desc = "";
			}

			buffer.add(new AnnotationRecord(chr, start, end, ("TF" + i), desc));
			if (line == null) {
				break;
			}
		}
		if (buffer.size() != 0) {
			AnnotationRecord r = buffer.firstElement();
			buffer.remove(0);
			return r;
			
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
		buffer.add(0, r);
		return true;
	}

	public static void main(String [] args){				//this main is for testing only.
		String input = "/projects/alirezak_prj/annotation_database/ECRbase/tfbs_promoters.hg18.knownGene.v102.txt";
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: Ignore adding system out to print stream
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		LB.notice("running");
		ECRTFBindingSites itr = new ECRTFBindingSites(LB, input);
		IterableIterator<AnnotationRecord> iitr = new IterableIterator<AnnotationRecord>(itr);
		Integer count = 0;
		for (AnnotationRecord j: iitr) {
			if (j == null) {
				break;
			}
			count ++;
			LB.notice(j.toString());
			if (count > 2) {
				break;
			}
		}
		LB.notice(count.toString());
		LB.die();
	}

}
