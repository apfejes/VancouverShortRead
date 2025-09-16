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

public class GwasCatalogIterator implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	private static final int FIELD_NUM = 5;
	
	public GwasCatalogIterator (Log_Buffer logbuffer, String source_file) {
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
	 * GWAS SNPs
	 * #bin    chrom   chromStart      chromEnd        id      
	 * 592     chr1    1005805 1005806 rs3934834       19851299        Johansson A     2009-10-22      Obesity (Silver Spring) Linkage and genome-wide association analysis of obesity-related phenotypes: association of weight with the MGAT1 gene.  Body mass index Up to 3,925 European individuals        NR      1p36.33 NR      rs3934834-G     0.80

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
		String input = "/projects/alirezak_prj/annotation_database/hg19/annovar/hg19_gwasCatalog.txt";
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: Ignore adding system out to print stream
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		LB.notice("running");
		GwasCatalogIterator  itr = new GwasCatalogIterator (LB, input);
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
