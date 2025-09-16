package src.projects.AnnotationDatabase.iterators;

import java.util.Vector;

import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;

/**
 * Vista Enhancers Regions Iterator
 * @author alirezak
 * @version 1.0
 * 
 */

public class VistaEnhancersIterator implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	private static final int FIELD_NUM = 6;
	
	public VistaEnhancersIterator (Log_Buffer logbuffer, String source_file) {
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
	Excerpted from the Vista Enhancer Handbook and Methods page at the Lawrence Berkeley National Laboratory (LBNL) website:

	The VISTA Enhancer Browser identifies distant-acting transcriptional enhancers in the human genome by coupling the identification of evolutionary conserved non-coding sequences with a moderate throughput mouse transgenesis enhancer assay.

	The "Experimental Dataset" of conserved non-coding human sequences has been tested for enhancer activity in transgenic mice. As of October 2006, approximately 300 elements were found in this portion of the database, and this number is expected to grow steadily. These sequences are based on UCSC human assembly hg17 (May 2004).

	Non-coding elements identified as conserved in human, mouse, and rat are lifted with primers, and the PCR fragment is cloned into a reporter vector that has a minimal promoter fused to LacZ. This is then injected into a fertilized mouse egg and the 11.5 day embryo is assayed for activity with lacZ stain. Whole-embryo in situ pictures are available on the LBNL website..

	To be defined as a positive enhancer, an element has to show reproducible expression in the same structure in at least three independent transgenic embryos. An element is defined as negative if at least five transgenic embryos have been obtained, but no reproducible expression was observed in any structure in at least three different embryos.

	Users should keep in mind that the assay captures only a single embryonic timepoint. A negative result reported in the experimental dataset does not necessarily imply that this conserved element is not a transcriptional enhancer, because it might be active at earlier or later timepoints in development.

	 * #bin    chrom   chromStart      chromEnd        id      
	609     chr1    3190581 3191428 element_705     900
	647     chr1    8130439 8131887 element_1833    900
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
			return (new AnnotationRecord(chr, Integer.valueOf(line[2]), Integer.valueOf(line[3]), line[4], line[5]));
		}
		return null;
	}
	
	public static void main(String [] args){				//this main is for testing only.
		String input = "/projects/alirezak_prj/annotation_database/hg19/vistaEnhancers.txt";
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: Ignore adding system out to print stream
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		LB.notice("running");
		VistaEnhancersIterator  itr = new VistaEnhancersIterator (LB, input);
		IterableIterator<AnnotationRecord> iitr = new IterableIterator<AnnotationRecord>(itr);
		Integer count = 0;
		for (AnnotationRecord j: iitr) {
			if (j == null) {
				break;
			}
			count ++;
			if (count > 100){
				break;
			}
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
