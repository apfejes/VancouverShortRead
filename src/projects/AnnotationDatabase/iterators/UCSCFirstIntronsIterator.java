package src.projects.AnnotationDatabase.iterators;

import java.util.Vector;


import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;

/**
 * USC First Introns Iterator
 * @author alirezak
 * @version 1.0
 * 
 */

public class UCSCFirstIntronsIterator implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	private static final int FIELD_NUM = 11;

	public UCSCFirstIntronsIterator  (Log_Buffer logbuffer, String source_file) {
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
			if (line.length != FIELD_NUM) {
				LB.error("bad file format");
				LB.debug(""+line.length);
				LB.die();
			}
			// ESCA-JAVA0076:magic number OK
			String chr = line[1];
			if (chr.startsWith("chr")) {
				chr = chr.substring(3);
			} 	
			int exonNum = Integer.valueOf(line[7]); //number of exons
			if (exonNum < 2) {
				//if there is only one exon, there is no first intron
				continue;
			}
			String [] exonStarts = line[8].split(",");
			String [] exonEnds = line[9].split(",");
			int start=0, end=0;

			if (line[2].equals("+")) {
				//first intron starts at the end of the first exon + 1 base
				start = Integer.valueOf(exonEnds[0]) + 1;
				//first intron ends at the start of the second exon - 1 base
				end = Integer.valueOf(exonStarts[1]) - 1;
				
			} else if (line[2].equals("-")) {
				//first intron starts at the end of the one to the last exon + 1 base
				start = Integer.valueOf(exonEnds[exonNum - 2]) + 1;
				//first intron ends at the start of the last exon - 1 base
				end = Integer.valueOf(exonStarts[exonNum - 1]) - 1;			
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
		UCSCFirstIntronsIterator   itr = new UCSCFirstIntronsIterator  (LB, input);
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
