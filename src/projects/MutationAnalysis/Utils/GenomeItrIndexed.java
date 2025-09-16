package src.projects.MutationAnalysis.Utils;

import java.io.File;
import java.io.FileInputStream;
import java.io.FileNotFoundException;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.util.HashMap;
import java.util.Vector;


//import src.lib.Chromosome;
import src.lib.Ensembl;
import src.lib.Utilities;
import src.lib.ioInterfaces.FastaIterator;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.Utilities.Utils;


/*
 * Human Genome fasta file header
 * >Y dna:chromosome chromosome:NCBI36:Y:2709521:57443437:1
*/

// ESCA-JAVA0100: ignore number of fields.
/**
 * @author alirezak
 * @version 1.0
 */
public class GenomeItrIndexed {
	
	private Log_Buffer LB;
	private static Ensembl Const;
	HashMap <String, Integer> validChrNames = null;
	Vector <String> invalidChrNames;
	private String genomePath = null;
	private static HashMap <String, RandomAccessFile> accessFiles;
	private static HashMap <String, byte[]> genome;
	
	public GenomeItrIndexed(Log_Buffer LB, String genomepath, String constantFile){
		genomePath = genomepath;
		this.LB = LB;
		convertToFlatFiles(constantFile); //this utility converts the DNA data into flat files for each chromosome. 
		accessFiles = new HashMap <String, RandomAccessFile> ();
		genome = new HashMap <String, byte[]> (); 
	}
	


	private void convertToFlatFiles(String constantFile) {
		Const = Ensembl.init(LB, "Human", constantFile, "A");
		validChrNames = new HashMap <String, Integer> ();
		invalidChrNames = new Vector<String> ();
		
		for(int i = 0; i < Const.get_number_of_chromosomes(); i++){
			String chrName = Utilities.translate_Current_Chromosome(Const.get_chromosome(i));
			validChrNames.put(chrName, i);
			if (Utils.fileExists(genomePath+"/"+chrName)){
				continue;
			}
			String fname = Const.getFastaFilename(chrName, "chr");
			if (!Utils.fileExists(fname)){
				if (Utils.fileExists(fname+".fa")){
					fname += ".fa";
				} else {
					LB.error("sequence file does not exist :" + fname);
					LB.die();
				}
			}
			LB.debug("fasta for " + chrName + " " + fname);
			FastaIterator fi = new FastaIterator(LB, fname);
			// ESCA-JAVA0282: ignore checking for hasNext
			String[] rrr = fi.next();
			FileOut fo = new FileOut (LB, genomePath+"/"+chrName, false);
			for (int j=0; j<rrr[1].length(); j++){
				fo.write(String.valueOf(rrr[1].charAt(j)));
			}
			fo.close();
		}
	}

	public char dnaAt(String chr, int index){

		String chrName = Utilities.translate_Current_Chromosome(chr);
		if (!accessFiles.containsKey(chrName)) {
			String chrFileName = genomePath+"/"+chrName; 
			File f = new File(chrFileName);
			RandomAccessFile rf = null;
			try {
				rf = new RandomAccessFile(f, "r");
			} catch (FileNotFoundException e) {
				LB.error("Cannot open the pileup file " + chrFileName);
				LB.die();
			}  
			accessFiles.put(chrName, rf);
		}
		
		try {
			// ESCA-JAVA0264:
			// ESCA-JAVA0285:
			accessFiles.get(chrName).seek(index - 1);
		} catch (IOException e) {
			LB.error("Cannot seek to the " + index + " in file " + chrName);
			LB.die();
		}
		
		try {
			return (char) accessFiles.get(chrName).readByte();
		} catch (IOException e) {
			LB.error("Error in reading read a char from " + chrName);
			LB.die();
		}		
		
		return ' ';
	}
	
	public long getChromosomeLength(String chr){ 
		String chrName = Utilities.translate_Current_Chromosome(chr);
		String chrFileName = genomePath+"/"+chrName; 
		File f = new File(chrFileName);
		if (!f.exists()){
			LB.error("No file found for chromosome " + chr );
			LB.die();
		}
		
		return (f.length());
		
	}

	public String substringFast(String chr, long start, long end) {
		if(!validChrNames.containsKey(chr)){
			if(!invalidChrNames.contains(chr)){
				LB.error(chr+ " is not a valid chromosome name");
				invalidChrNames.add(chr);
			}
			return null;
		}

		long chrLength = getChromosomeLength(chr);
		if (end >= chrLength ){
			LB.error(chr + ":" + start + "-" + end + " out of chromosome range " + chrLength);
			return null;
		}

		String chrName = Utilities.translate_Current_Chromosome(chr);
		if (genome.containsKey(chrName)){
			StringBuffer bf = new StringBuffer();
			for (long i=start-1; i<end; i++){
				bf.append((char)genome.get(chrName)[(int) i]);
			}
			return bf.toString();
		}
		
		String chrFileName = genomePath+"/"+chrName;
		try {
			FileInputStream fis =
				new FileInputStream(chrFileName);
			// ESCA-JAVA0067:
			byte buf[] = new byte[(int) chrLength];
			fis.read(buf);
			fis.close();
			genome.put(chrName, buf);
		}
		catch (IOException e) {
			LB.die();
		}
		StringBuffer bf = new StringBuffer();
		for (long i=start-1; i<end; i++){
			bf.append((char)genome.get(chrName)[(int) i]);
		}
		return bf.toString();

	}
	
	public String substringLowMemory(String chr, long start, long end) {

		if(!validChrNames.containsKey(chr)){
			if(!invalidChrNames.contains(chr)){
				LB.error(chr+ " is not a valid chromosome name");
				invalidChrNames.add(chr);
			}
			return null;
		}

		if (end >= getChromosomeLength(chr)){
			LB.error(start + ":" + end + " out of chromosome range");
			return null;
		}

		String chrName = Utilities.translate_Current_Chromosome(chr);
		String chrFileName = genomePath+"/"+chrName; 
		
		
		File f = new File(chrFileName);

		if (!accessFiles.containsKey(chrName)) { 
			RandomAccessFile rf = null;
			try {
				rf = new RandomAccessFile(f, "r");
			} catch (FileNotFoundException e) {
				LB.error("Cannot open the file " + chrFileName);
				LB.die();
			}  
			accessFiles.put(chrName, rf);
		} 
		
		try {
			// ESCA-JAVA0285:
			accessFiles.get(chrName).seek(start - 1);
		} catch (IOException e) {
			LB.error("Cannot seek to the " + start + " in file " + chrName);
			LB.die();
		}

		String ret = "";
		for (int i=0; i<end-start+1; i++){
			try {
				ret += (char) accessFiles.get(chrName).readByte();
			} catch (IOException e) {
				LB.error("Error in reading read a char from " + chrName);
				LB.die();
			}
		}
		
		return ret;
	}

	public static void main(String [] args){
		Log_Buffer LB = Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: ignore use of system.out
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		String path = "/projects/alirezak_prj/genomes/hg19";
		GenomeItrIndexed g = new GenomeItrIndexed(LB, path, "/home/alirezak/workspaces/workspace/Vancouver_Package/lib/constants_hg19.conf");
		
		for(int chr = 1; chr < 22; chr++){
			String chrName = "" + chr;
			LB.notice(chrName);
			// ESCA-JAVA0076:
			LB.notice(g.substringFast(chrName, 10000, 10200));
			// ESCA-JAVA0076:
			LB.notice(g.substringLowMemory(chrName, 10000, 10200));
		}
		LB.die();
	}

}
