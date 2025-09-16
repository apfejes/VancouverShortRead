package src.projects.AnnotationDatabase.iterators;

import java.util.Vector;

import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;

/**
 * UCSC's promoters (1kb downstream and upstream of Trascription Start Sites (TSS) )
 * @author alirezak
 * @version 1.0
 * 
 */

public class UCSCPromotersIterator implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	private static final int FIELD_NUM = 11;

	private static final Integer PROMOTER_WINDOW = 1000;
	
	public UCSCPromotersIterator (Log_Buffer logbuffer, String source_file) {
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
	
	
	// ESCA-JAVA0277:
	/** format
	 #hg18.knownGene.name	hg18.knownGene.chrom	hg18.knownGene.strand	hg18.knownGene.txStart	hg18.knownGene.txEnd	hg18.knownGene.cdsStart	hg18.knownGene.cdsEnd	hg18.knownGene.exonCount	hg18.knownGene.exonStarts	hg18.knownGene.exonEnds	hg18.kgXref.geneSymbol
	 uc001aaa.2	chr1	+	1115	4121	1115	1115	3	1115,2475,3083,	2090,2584,4121,	BC032353
	 uc010nxq.1      chr1    +       11873   14409   12189   13639   3       11873,12594,13402,      12227,12721,14409,      B7ZGX9  uc010nxq.1 hg19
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
			int start=0, end=0;
			if (line[2].equals("+")) {
				start = Integer.valueOf(line[3]);
				end = Integer.valueOf(line[3]) + PROMOTER_WINDOW;
			} else if (line[2].equals("-")) {
				start = Integer.valueOf(line[4]);
				end = Integer.valueOf(line[4]) + PROMOTER_WINDOW;				
			} else {
				LB.error("bad format +/- expected");
				LB.die();
			}
			start = start < 0 ? 0:start;
			return (new AnnotationRecord(chr, start, end, line[10], line[0]));
		}
		return null;
	}
	
	public static void main(String [] args){				//this main is for testing only.
		String input = "/projects/alirezak_prj/annotation_database/ucsc-known-genes/hg18-knownGenes.txt";
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: Ignore adding system out to print stream
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		LB.notice("running");
		UCSCPromotersIterator  itr = new UCSCPromotersIterator (LB, input);
		IterableIterator<AnnotationRecord> iitr = new IterableIterator<AnnotationRecord>(itr);
		Integer count = 0;
		for (AnnotationRecord j: iitr) {
			if (j == null || count > 10) {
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
