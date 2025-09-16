package src.projects.AnnotationDatabase.iterators;

import java.util.Vector;


import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;
import src.projects.Utilities.Utils;

/**
 * 3PUTR from the UCSC's known gene iterator.
 * @author alirezak
 * @version 1.0
 * 
 */

public class KnownPromoterIterator implements AnnotationIterator {

	
	private static final int WINDOW = 1000;

	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	
	public KnownPromoterIterator  (Log_Buffer logbuffer, String source_file) {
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
	#name   chrom   strand  txStart txEnd   cdsStart        cdsEnd  exonCount       exonStarts      exonEnds        proteinID       alignID geneSymbol
	uc001aaa.3      chr1    +       11873   14409   11873   11873   3       11873,12612,13220,      12227,12721,14409,              uc001aaa.3      DDX11L1
	uc010nxr.1      chr1    +       11873   14409   11873   11873   3       11873,12645,13220,      12227,12697,14409,              uc010nxr.1      DDX11L1
	uc010nxq.1      chr1    +       11873   14409   12189   13639   3       11873,12594,13402,      12227,12721,14409,      B7ZGX9  uc010nxq.1      DDX11L9
	 @return AnnotationRecord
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
			if (line[0].startsWith("#")) {
				continue;
			}
			if (line.length < 13) {
				LB.error("bad file format");
				LB.debug(""+line.length + "\t" + Utils.stringArrayToString(line, "/"));
				LB.die();
			}
			int cdnStart = Integer.valueOf(line[5]);
			int cdnEnd = Integer.valueOf(line[6]);
			if (cdnStart == cdnEnd){
				//this is a non-coding gene therefore UTR is defined for it.
				continue;
			}
			int txStart = Integer.valueOf(line[3]);
			int txEnd = Integer.valueOf(line[4]);
			
			String chr = "";
			if (line [1].startsWith("chr")) {
				chr = line [1].substring(3);
			} else {
				chr = line [1];
			}
			if (line[2].equals("+")){
				return new AnnotationRecord(chr, txStart - WINDOW, txStart, line[12], line[0]);
			} else {
				return new AnnotationRecord(chr, txEnd, txEnd + WINDOW, line[12], line[0]);
			}
		}
		return null;
	}
	
	public static void main(String [] args){				//this main is for testing only.
		String input = "/projects/alirezak_prj/annotation_database/hg19/hg19_knownGenes_formatted.txt";
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: Ignore adding system out to print stream
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		LB.notice("running");
		KnownPromoterIterator itr = new KnownPromoterIterator(LB, input);
		IterableIterator<AnnotationRecord> iitr = new IterableIterator<AnnotationRecord>(itr);
		Integer count = 0;
		for (AnnotationRecord j: iitr ) {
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
