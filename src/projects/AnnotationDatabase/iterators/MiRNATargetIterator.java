package src.projects.AnnotationDatabase.iterators;

import java.util.HashSet;
import java.util.Vector;

import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;
import src.projects.Utilities.Utils;


/**
 * Simple Junction Iterator
 * @author VSRAP
 * @version $Revision: 2939 $
 * 
 */

public class MiRNATargetIterator implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	
	public MiRNATargetIterator (Log_Buffer logbuffer, String source_file) {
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
	##GROUP SEQ     METHOD  FEATURE CHR     START   END     STRAND  PHASE   SCORE   PVALUE_OG       TRANSCRIPT_ID   EXTERNAL_NAME
	Similarity      mmu-miR-707     miRanda miRNA_target    2       120824620       120824640       +       .       15.3548 2.796540e-02    ENST00000295228 INHBB
	Similarity      hsa-miR-647     miRanda miRNA_target    2       120824263       120824281       +       .       16.3205 3.701400e-06    ENST00000295228 INHBB
	@return AnnotationRecord
	 */
	
	public AnnotationRecord next() {
		if (buffer.size() != 0) {
			AnnotationRecord r = buffer.firstElement();
			buffer.remove(0);
			return r;
			
		}


		String [] line = null;
		while( (line = in.get_next()) != null){
			if (line[0].startsWith("#")){
				continue;
			}
			if (line.length < 12) {
				LB.error("bad file format " + line.length + "\t" + Utils.stringArrayToString(line, "\t"));
				LB.die();
			}
			if (!line[1].startsWith("hsa")){
				//import human target sites only
				continue;
			}
			
			String chr = line[4];
			int start = Integer.valueOf(line[5]);
			int end = Integer.valueOf(line[6]);
			String name = line[1];

			//returning the p-value as the description 
			return (new AnnotationRecord(chr, start, end, name, line[10]));
		}
		return null;
	}
	
	public static void main(String [] args){				//this main is for testing only.
		String input = "/projects/alirezak_prj/annotation_database/miRNA_Targets/v5.txt.homo_sapiens";
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: Ignore adding system out to print stream
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		LB.notice("running");
		MiRNATargetIterator itr = new MiRNATargetIterator(LB, input);
		IterableIterator<AnnotationRecord> iitr = new IterableIterator<AnnotationRecord>(itr);
		Integer count = 0;
		HashSet <String> uniqueNames = new HashSet <String> ();
		for (AnnotationRecord j: iitr) {
			if (j == null) {
				break;
			}
			uniqueNames.add(j.getAnnotationName());
			count ++;
			LB.notice(j.toString());
		}
		LB.notice("records: " + count.toString() + " unique targets: " + uniqueNames.size());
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
