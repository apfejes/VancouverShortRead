package src.projects.AnnotationDatabase.iterators;

import java.util.Vector;


import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;

/**
 * UCSC's known gene iterator.
 * @author alirezak
 * @version 1.0
 * 
 */

public class EnsGenesIterator_hg19 implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	
	public EnsGenesIterator_hg19  (Log_Buffer logbuffer, String source_file) {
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
	 * 587     ENST00000425496 chr1    +       324755  328453  328453  328453  2       324755,327551,  326514,328453,  0       ENSG00000237094 none    none    -1,-1,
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
		int charIndex = 2;
		int startIndex = 4;
		int endIndex = 5;
		while( (line = in.get_next()) != null){
			if (line[0].startsWith("#")) {
				continue;
			}
			if (line.length != 16) {
				LB.error("bad file format");
				LB.debug(""+line.length);
				LB.die();
			}
			String chr = "";
			if (line [charIndex].startsWith("chr")) {
				chr = line [charIndex].substring(3);
			} else {
				chr = line [charIndex];
			}
			// ESCA-JAVA0076:magic no OK
			return (new AnnotationRecord(chr, Integer.valueOf(line[startIndex]), Integer.valueOf(line[endIndex]), line[1], line[1]+":"+line[12] /* name1:name2*/));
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
		EnsGenesIterator_hg19 itr = new EnsGenesIterator_hg19(LB, input);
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
