package src.projects.AnnotationDatabase.iterators;

import java.util.Vector;


import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;
import src.projects.Utilities.Utils;

/**
 * Introns from the UCSC's known gene iterator.
 * @author alirezak
 * @version 1.0
 * 
 */

public class KnownIntronsIterator implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	
	public KnownIntronsIterator  (Log_Buffer logbuffer, String source_file) {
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
			String chr = "";
			if (line [1].startsWith("chr")) {
				chr = line [1].substring(3);
			} else {
				chr = line [1];
			}
			String [] eStart = line[8].split(",");
			String [] eEnd = line[9].split(",");
			AnnotationRecord toRet = null;
			boolean first = true;
			for (int i = 0; i<eStart.length - 1; i++){
				if (first){
					first = false;
					toRet = new AnnotationRecord(chr, Integer.valueOf(eEnd[i]), Integer.valueOf(eStart[i + 1]), line[12]+"_"+(i+1), line[0]+"_"+(i+1));
				} else {
					buffer.add(new AnnotationRecord(chr, Integer.valueOf(eEnd[i]), Integer.valueOf(eStart[i + 1]), line[12]+"_"+(i+1), line[0]+"_"+(i+1)));
				}
			}
			// ESCA-JAVA0076:magic no OK
			if (toRet != null){
				return toRet;
			}
		}
		return null;
	}
	
	public static void main(String [] args){				//this main is for testing only.
		String input = "/projects/alirezak_prj/annotation_database/hg19/annovar/hg19_knownGene.txt";
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: Ignore adding system out to print stream
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		LB.notice("running");
		KnownIntronsIterator itr = new KnownIntronsIterator(LB, input);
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
