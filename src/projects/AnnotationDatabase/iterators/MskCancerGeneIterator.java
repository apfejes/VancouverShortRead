package src.projects.AnnotationDatabase.iterators;

import java.util.HashSet;
import java.util.Vector;


import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;
import src.projects.Utilities.Utils;

/**
 * Memorial Sloan Kettering Cancer Gene list
 * @author alirezak
 * @version 1.0
 * 
 */

public class MskCancerGeneIterator implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	HashSet <String> cancerGeneName;
	
	public MskCancerGeneIterator  (Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		in = new FileIn (LB, source_file, "\t", true);
		buffer = new Vector<AnnotationRecord>();
		cancerGeneName = new HashSet <String> ();
		
		FileIn in = new FileIn (LB, "/projects/alirezak_prj/annotation_database/hg18/cancer_genes_memorial_sloan_kettering/Table.txt", "\t", false);
		String [] line = null;
		while ((line = in.get_next()) != null){
			cancerGeneName.add(line[1]);
		}
		LB.debug(cancerGeneName.size() + " cancer genes identified");
		in.close();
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
			if (!cancerGeneName.contains(line[12])){
				continue;
			}
			String chr = "";
			if (line [1].startsWith("chr")) {
				chr = line [1].substring(3);
			} else {
				chr = line [1];
			}

			// ESCA-JAVA0076:magic no OK
			return (new AnnotationRecord(chr, Integer.valueOf(line[3]), Integer.valueOf(line[4]), line[12], line[0]));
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
		MskCancerGeneIterator itr = new MskCancerGeneIterator(LB, input);
		IterableIterator<AnnotationRecord> iitr = new IterableIterator<AnnotationRecord>(itr);
		Integer count = 0;
		for (AnnotationRecord j: iitr ) {
			if (j == null ) {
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
