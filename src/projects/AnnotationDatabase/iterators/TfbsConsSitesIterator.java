package src.projects.AnnotationDatabase.iterators;

import java.util.Vector;

import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;

/**
 * Oregano Regulatory Regions Iterator
 * @author alirezak
 * @version 1.0
 * 
 */

public class TfbsConsSitesIterator implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	private static final int FIELD_NUM = 8;
	private static final double MIN_SCORE = 3.5;
	
	public TfbsConsSitesIterator (Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		in = new FileIn (LB, source_file, "\t", true);
		buffer = new Vector<AnnotationRecord>();
	}
	
	public void remove() { 
	    throw new UnsupportedOperationException(); 
	}
	
	public void close(boolean verbose) {
		this.in.close();
		LB.notice(filename + " closed successfully");	
	}
	
	
	/** format
	 * 
	 *  	
	This track contains the location and score of transcription factor binding sites conserved in the human/mouse/rat alignment. 
	A binding site is considered to be conserved across the alignment if its score meets the threshold score for its binding matrix in all 3 species. 
	The score and threshold are computed with the Transfac Matrix Database (v7.0) created by Biobase. 
	The data are purely computational, and as such not all binding sites listed here are biologically functional binding sites. 
	 *
	 * #bin    chrom   chromStart      chromEnd        id      
	 *591     chr1    894640  894654  V$P300_01       842     -       1.68
	 * @return AnnotationRecord
	 */
	
	public AnnotationRecord next() {
		if (buffer.size() != 0) {
			AnnotationRecord r = buffer.firstElement();
			buffer.remove(0);
			return r;
			
		}

		String [] line = null;
		//Since a single line can return more than one record, check to see if there is anything in the buffer.
		while( (line = in.get_next()) != null){
			if (line[0].startsWith("#")){
				continue;
			}
			if (line.length < FIELD_NUM) {
				LB.error("bad file format");
				LB.debug(""+line.length);
				LB.die();
			}
			// ESCA-JAVA0076:magic number OK
			String chr = line[1];
			if (chr.startsWith("chr")) {
				chr = chr.substring(3);
			} 	
			if (Double.valueOf(line[7]) < MIN_SCORE){
				continue;
			}
			return (new AnnotationRecord(chr, Integer.valueOf(line[2]), Integer.valueOf(line[3]), line[4], line[7]));
		}
		return null;
	}
	
	public static void main(String [] args){				//this main is for testing only.
		String input = "/projects/alirezak_prj/annotation_database/hg19/annovar/hg19_tfbsConsSites.txt";
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: Ignore adding system out to print stream
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		LB.notice("running");
		TfbsConsSitesIterator  itr = new TfbsConsSitesIterator (LB, input);
		IterableIterator<AnnotationRecord> iitr = new IterableIterator<AnnotationRecord>(itr);
		Integer count = 0;
		for (AnnotationRecord j: iitr) {
			if (j == null) {
				break;
			}
			count ++;
			//LB.notice(j.toString());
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
