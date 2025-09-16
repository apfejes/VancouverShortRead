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

public class WgRnaIterator implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	private static final int FIELD_NUM = 10;
	
	public WgRnaIterator (Log_Buffer logbuffer, String source_file) {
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
	 * This track displays positions of four different types of RNA in the human genome:

    * precursor forms of microRNAs (pre-miRNAs)
    * C/D box small nucleolar RNAs (C/D box snoRNAs)
    * H/ACA box snoRNAs
    * small Cajal body-specific RNAs (scaRNAs) 

		C/D box and H/ACA box snoRNAs are guides for the 2'O-ribose methylation and the pseudouridilation, respectively, of rRNAs and snRNAs, 
		although many of them have no documented target RNA. The scaRNAs guide modifications of the spliceosomal snRNAs transcribed by RNA polymerase II, 
		and often contain both C/D and H/ACA domains.
		
	 * #bin    chrom   chromStart      chromEnd        id      
	 *  585     chr1    30365   30503   hsa-mir-1302-2  0       +       0       0       miRNA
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
			return (new AnnotationRecord(chr, Integer.valueOf(line[2]), Integer.valueOf(line[3]), line[4], line[9]));
		}
		return null;
	}
	
	public static void main(String [] args){				//this main is for testing only.
		String input = "/projects/alirezak_prj/annotation_database/hg19/annovar/hg19_wgRna.txt";
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: Ignore adding system out to print stream
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		LB.notice("running");
		WgRnaIterator  itr = new WgRnaIterator (LB, input);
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
