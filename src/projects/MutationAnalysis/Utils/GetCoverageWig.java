package src.projects.MutationAnalysis.Utils;

import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Tuple;
import src.projects.MutationAnalysis.BAMBrowser;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.libs.PSQLutils;

/**
 * for a given library and a genome interval it writes the coverage data as a wig format in the output file. 
 * @author alirezak
 * @version 1.0
 */
public class GetCoverageWig {
	
	private GetCoverageWig(){
		
	}
	
	public static void writeCoverageWigSAM(Log_Buffer LB, String library, String chromosome, int start, int end, 
			String output, String trackName, int R, int G, int B, PSQLutils psqlu, String genomePath, String constantFile){
		AnnotationDButils.init(LB, psqlu);
		Tuple <String, Tuple<String, String>> t = AnnotationDButils.getBamFileLocation(library, "");
		String bamFile = t.get_second().get_first();
		String indexFile = t.get_second().get_second();
		writeCoverageWigSAM(LB, chromosome, start, end, bamFile, indexFile, output, trackName, R, G, B, genomePath, constantFile);
		
	}

	public static void writeCoverageWigSAM(Log_Buffer LB, String chromosome, int start, int end, String bamFile,
			String indexFile, String output, String trackName, int R, int G, int B, String genomePath, String constantFile) {
		LB.debug(bamFile);
		BAMBrowser bb = BAMBrowser.getInstance(LB, bamFile, indexFile, genomePath, constantFile);
		
		if (bb == null){
			LB.error("cannot initiate a bam browser for " + bamFile);
			return;
		}
		
		short [] coverage = bb.getCoverage(chromosome, start, end);
		short maxCov = Utils.maxInArray(coverage);
		maxCov = 15000;
		String chrName = chromosome;
		if (!chromosome.startsWith("chr")){
			chrName = "chr" + chrName;
		}
		FileOut out = new FileOut (LB, output, false);
		out.writeln("browser position " + chrName+":"+start+"-"+end);
		out.writeln("track type=wiggle_0 name=\""+trackName+"\" description=\"" +
				trackName + "\" visibility=full autoScale=off viewLimits=0.0:" + maxCov +
						" color=" + R + "," + G + "," + B + " yLineMark=11.76 yLineOnOff=on priority=10");
		out.writeln("fixedStep chrom=" + chrName + " start=" + start
				+ " step=1\n");
		for (int i : coverage ) {
			out.writeln(String.valueOf(i));
		}

		out.close();
	}
	
	//for testing purpose.
	public static void main (String [] args) {
		Log_Buffer LB = Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		PSQLutils psqluADB = new PSQLutils(LB, 
				"/home/alirezak/workspace/Vancouver_Package/lib/PSQL.conf", "AnnotationDB");
		
		
		String chr = "14";
		int start = 105273725;
		int end = 105401515;
		String library = "HS1362";
		library = "HS0648";
		String out = "/projects/alirezak_prj/somatic_mutations/compiled.Feb.18.2011/analysis_results/testing/selection/coverage/" +
				library + "_IGHG1.wig";
		// ESCA-JAVA0076:
		String genomePath = "/projects/alirezak_prj/genomes/hg18";
		String constantFile = "workspaces/workspace/Vancouver_Package/lib/constants_hg19.conf";
		writeCoverageWigSAM(LB, library, chr, start, end, out, library, 100, 100, 100, psqluADB, genomePath, constantFile);
		LB.close();
	}
}
