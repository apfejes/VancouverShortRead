package src.projects.AnnotationDatabase.iterators;

import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.File;
import java.io.FileInputStream;
import java.io.FileNotFoundException;
import java.io.IOException;
import java.util.Vector;


import src.lib.IterableIterator;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;

/**
 * Cosmic Variation Iterator
 * @author alirezak
 * @version 1.0
 * 
 */

public class COSMICIterator implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;

    FileInputStream fis = null;
    BufferedInputStream bis = null;
    DataInputStream in = null;

	public COSMICIterator (Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		File file = new File(this.filename);
		try {
			fis = new FileInputStream(file);
		} catch (FileNotFoundException e) {
			LB.error(source_file + " cannot be oppened");
		}
		bis = new BufferedInputStream(fis);
		in = new DataInputStream(bis);
		buffer = new Vector<AnnotationRecord>();
	}
	
	public void remove() { 
	    throw new UnsupportedOperationException(); 
	}
	
	public void close(boolean verbose) {
		try {
			this.in.close();
		} catch (IOException e) {
			LB.error(filename + " was not closed successfully");
			LB.die();
		}
		LB.notice(filename + " closed successfully");	
	}
	
	public boolean isInteger( String input )  
	{  

		try  
		{  
			Integer.parseInt( input );  
			return true;  
		}  
		catch( NumberFormatException e)  
		{  
			return false;  
		}  
	}

	// ESCA-JAVA0277:
	/** format
	 * #Gene_name:0	Accession_Number:1	HGNC_ID:2	Sample_name:3	Primary_site:4	Site_subtype:5	Primary_histology:6	Histology_subtype:7	Mutation_ID:8	Mutation_CDS:9	
	 * Mutation_AA:10	Mutation_Description:11	Mutation-zygosity:12	NCBI36_genome_position:13	NCBI36_strand:14	GRCh37_genome_position:15	GRCh37_strand:16	Pubmed_PMID:17	
	 * A1CF	ENST00000374001	24086	Br27P	central_nervous_system	brain	glioma	astrocytoma_Grade_IV	40879	c.976G>A	p.E326K	Substitution - Missense	het	10:52245937-52245937	-	10:52575931-52575931	-	18772396
	 * 
	 * TP53	NM_000546	11998	Pa214X	pancreas	NS	NS	NS	85575	c.464_481del18	p.R156_A161del	Deletion - In frame	het			17:7578449-7578466	-	

	 * 
	 * @return next AnnotationRecord
	 */
	@SuppressWarnings("deprecation")
	public AnnotationRecord next() {
		if (buffer.size() != 0) {
			AnnotationRecord r = buffer.firstElement();
			buffer.remove(0);
			return r;
			
		}

		String line = null;
		try {
			while( (line = in.readLine()) != null){
				if (line.startsWith("#")) {
					//this is supposed to be the header
					continue;
				}
				String [] lineArray = (line+"\tD").split("\t"); //the lines that end with "\t" will not split properly by the "split" function thus a "\tD" is added to avoid this.
				if (lineArray.length < 19) {
					LB.warning("bad file format " + line); 
					continue;
				}
				int coordIndex=-1;
				boolean found = false;
				for (coordIndex=0; coordIndex < lineArray.length; coordIndex++) {
					String [] ss = lineArray[coordIndex].split(":");
					if (ss.length != 2 || !isInteger(ss[0])) {
						continue;
					}
					ss = ss[1].split("-");
					if (ss.length != 2 || !isInteger(ss[0]) || !isInteger(ss[1])) {
						continue;
					}
					found = true;
					break;
				}
				if (!found) {
					continue;
				}

				String desc = "MUTATION_ID:"+lineArray[8]+";GENE_NAME:"+lineArray[0];
				String [] coord = lineArray[coordIndex].split(":");
				String chr = "";
				if (coord[0].startsWith("chr")) {
					chr = coord[0].substring(3);
				} else {
					chr = coord[0];
				}
				coord = coord[1].split("-");
				return (new AnnotationRecord(chr, Integer.valueOf(coord[0]), Integer.valueOf(coord[1]), lineArray[11], desc));
			}
		} catch (NumberFormatException e) {
			return null;
		} catch (IOException e) {
			return null;
		}
		return null;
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

	public static void main(String [] args){				//this main is for testing only.
		
		String input = "/projects/alirezak_prj/annotation_database/cosmic/CosmicMutantExport_v51_270111.tsv";
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: Ignore adding system out to print stream
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		LB.notice("running");
		COSMICIterator itr = new COSMICIterator(LB, input);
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

}
