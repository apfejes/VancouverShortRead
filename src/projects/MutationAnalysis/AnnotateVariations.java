package src.projects.MutationAnalysis;
import java.io.File;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Tuple;
import src.projects.AnnotationDatabase.libs.PsqlAnnotationRetrieve;
import src.projects.MutationAnalysis.Iterators.GenericVariationRecordItr;
import src.projects.MutationAnalysis.objects.AnnotationSummary;
import src.projects.MutationAnalysis.objects.VariationAnnotationRecord;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.objects.SNP_TYPE;
import src.projects.VariationDatabase.objects.VariationRecord;

/**
 * 
 * @author alirezak
 * @version 1.0
 */

//time java_cur -cp .:/home/alirezak/workspaces/workspace/Vancouver_Package/classes/:../lib/mysql-connector-java-5.1.6-bin.jar:../lib/postgresql-9.0-801.jdbc4.jar:/home/alirezak/workspaces/workspace/Ensj/build/ensj-41-BCGSC.jar:../lib/sam-1.42.jar src/projects/MutationAnalysis/AnnotateVariations -psql ../lib/PSQL.conf -db_name AnnotationDB_hg19 -snp_path /projects/alirezak_prj/NBL_analysis/snps/ -out_path /projects/alirezak_prj/NBL_analysis/snps/annotated/ -window 0

public class AnnotateVariations {




	//To retrieve annotated variations instead of loading snps and indels separately and then annotating them.
	//The option is used when the variations have already been annotated.

	private static String outputPath;
	private static String indelPath;
	private static String snpPath;
	private static String psqlFile;
	private static String databaseName;

	private static Log_Buffer LB;
	private static int annotationExtension = 0;
	private static int batchSize ;
	//private static boolean unformattedInput = true;
	private static String format;
	
	private AnnotateVariations(){}


	private static ArrayList <VariationRecord> loadIndels(String inFile) {
		ArrayList <VariationRecord> res = new ArrayList <VariationRecord> ();
		if (inFile == null || inFile.length() == 0){
			return res;
		}
		/**
		#       id      type    chromosome      position        start   end     length  note    cancer_count    normal_count    cancer_libs     control_libs
		17952867        I       10      57177   57177   57179   2       A01418  1       0       A01418
		 */  
		LB.debug("reading indel file:" + inFile);
		FileIn in = new FileIn (LB, inFile, "\t", true);
		String [] line = null;
		int idIndex = 0;
		int typeIndex = 1;
		int chrIndex = 2;
		int startIndex = 4;
		int endIndex = 5;
		int libIndex = 7;
		int cancerCountIndex = 8;
		int normalCountIndex = 9;
		while ((line = in.get_next())!=null){
			if (line[0].startsWith("#")){
				continue;
			} 

			// ESCA-JAVA0076:
			if (line.length < 10){
				LB.error("unexpected # of fields in input file " + inFile + "\t" + Utils.stringArrayToString(line, "\t") + "-" + line.length);
				LB.die();
			}
			/*
			String tail = "";
			for (int i=10; i<line.length; i++){
				if (tail.length() == 0){
					tail = line[i];
				} else {
					tail += "\t" + line[i];
				}
			}*/
			// ESCA-JAVA0076:
			res.add(new VariationRecord(line[typeIndex].charAt(0), line[chrIndex], Integer.valueOf(line[idIndex]), Integer.valueOf(line[startIndex]), Integer.valueOf(line[endIndex]), 
					" " , " ",	line[libIndex], SNP_TYPE.UNKNOWN, Integer.valueOf(line[cancerCountIndex]), Integer.valueOf(line[normalCountIndex]), ""));
		}
		return res;
	}

	private static ArrayList <VariationRecord> loadSNPs(String snpFile, String format) {
		ArrayList <VariationRecord> res = new ArrayList <VariationRecord> ();
		
		GenericVariationRecordItr itr = new GenericVariationRecordItr (LB, snpFile, format);
		for (VariationRecord vr:itr){
			res.add(vr);
		}
		LB.debug(res.size() + " snps are read from file " + snpFile);
		itr.close();
		return res;
	}
	

	private static ArrayList <VariationRecord> loadVariations(String snpFile, String inFile, String delFile, String format) {

		ArrayList <VariationRecord> variations = loadSNPs(snpFile, format);
		variations.addAll(loadIndels(inFile));
		variations.addAll(loadIndels(delFile));
		Collections.sort(variations);
		return variations;
	}

	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
			add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_DB_NAME [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_FORMAT[ParseInput.FIELD_NAME]);
		}
	};

	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
			add(ParseInput.PARAM_WINDOW [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_INDEL_PATH [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_SNP_PATH [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_BATCH_SIZE[ParseInput.FIELD_NAME]);
			
		}
	};




	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psqlFile 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		outputPath	= 					pi.get(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
		indelPath	= 					pi.get(ParseInput.PARAM_INDEL_PATH	[ParseInput.FIELD_NAME]);
		snpPath	= 					pi.get(ParseInput.PARAM_SNP_PATH	[ParseInput.FIELD_NAME]);
		databaseName	= 		pi.get(ParseInput.PARAM_DB_NAME		[ParseInput.FIELD_NAME]);
		format = 		pi.get(ParseInput.PARAM_FORMAT	[ParseInput.FIELD_NAME]);
		annotationExtension = Integer.valueOf(pi.get(ParseInput.PARAM_WINDOW[ParseInput.FIELD_NAME]));
		batchSize = Integer.valueOf(pi.get(ParseInput.PARAM_BATCH_SIZE[ParseInput.FIELD_NAME]));
		if (snpPath == null && indelPath == null){
			LB.error("need to specify at least one of the indel or snp paths");
			LB.die();
		}

	}


	private static void writeVariations(ArrayList<VariationAnnotationRecord> variationAnnotations, String fname) {
		FileOut fo = new FileOut(LB, fname, false);
		fo.writeln("#"+VariationRecord.header()+"\tannotation_records[" + AnnotationSummary.header() + ",...]");
		for (VariationAnnotationRecord va: variationAnnotations) {
			fo.writeln(va.getVariation().toString() + "\t" + va.annotString());
		}
		fo.close();
	}

	/**
	 * retrieves the annotations within the range of a batch of variations then process the list 
	 * of annotations to assign each one to the appropriate individual variation in the batch.
	 * this is more efficient as we reduce the number of queries to the annotation database.
	 * @param variations
	 * @param extension
	 * @return
	 */

	private static ArrayList<VariationAnnotationRecord> annotateVariationsBatch(
			ArrayList<VariationRecord> variations, int extension) {
		ArrayList<VariationAnnotationRecord> res = new ArrayList<VariationAnnotationRecord> ();
		PsqlAnnotationRetrieve psqlar = new PsqlAnnotationRetrieve (LB, psqlFile, databaseName);
		int c = 0, b = 0;
		int index = 0, lastIndex = 0;
		while (index < variations.size()) {
			//processing a batch
			b++;
			lastIndex = index;
			int start = Integer.MAX_VALUE, end = -1;
			String lastChr = variations.get(lastIndex).getChr();
			//finding the boundaries of the batch
			for(;index < variations.size() && 
			index - lastIndex < batchSize 
			&& variations.get(index).getChr().equals(lastChr); index++){
				if (start > variations.get(index).getStart()) {
					start = variations.get(index).getStart();
				}
				if (end < variations.get(index).getEnd()) {
					end = variations.get(index).getEnd();
				}
			}

			//no batch is remained for processing
			if (index == lastIndex) {
				break;
			}
			LB.debug("processing batch:" + b + " chr:" + lastChr + " start:" + start + " end:" + end);
			//retrieving annotations for the batch
			ArrayList<AnnotationSummary> annList = psqlar.retrieveAnnotationsSummary(lastChr, start, end, extension);
			LB.debug(annList.size() + " annotations retrieved");
			if(annList.size() != 0) {
				for (int i = lastIndex; i<index;i++){
					ArrayList<AnnotationSummary> curAnnotations = new ArrayList<AnnotationSummary> ();  
					for (AnnotationSummary as:annList) {
						if (variations.get(i).getEnd() + extension >= as.getStart() &&
								variations.get(i).getStart() - extension <= as.getEnd() ){
							//annotation as overlaps variations.get(i)
							curAnnotations.add(as);
						}
					}
					res.add(new VariationAnnotationRecord(variations.get(i), curAnnotations));
					if(curAnnotations.size() != 0) {
						c ++;
					}
				}
			}
			/*
			if (c > 10) {
				break;
			}
			 */
		}
		psqlar.close();
		LB.debug("annotations found:" + c);
		return res;
	}

	@SuppressWarnings("unused")
	private static ArrayList<VariationAnnotationRecord> annotateVariations(
			ArrayList<VariationRecord> variations, int extension) {
		ArrayList<VariationAnnotationRecord> res = new ArrayList<VariationAnnotationRecord> ();
		PsqlAnnotationRetrieve psqlar = new PsqlAnnotationRetrieve (LB, psqlFile, databaseName);
		int c = 0;
		for (VariationRecord v:variations) {
			ArrayList<AnnotationSummary> annList = psqlar.retrieveAnnotationsSummary(v.getChr(), 
					v.getStart(), v.getEnd(), extension);
			if (annList != null && annList.size() != 0) {
				c++;
				res.add(new VariationAnnotationRecord(v, annList));
			}
			if (c > 10) {
				break;
			}
		}
		psqlar.close();
		LB.debug("annotations found:" + c);
		return res;
	}

	private static ArrayList <Tuple <String, Tuple <String, String>>> getIndelSNPfileMap(){
		if (indelPath == null && snpPath == null){
			LB.error("specify at least one path for indels or snps path ");
			LB.die();
		}

		String [] snpFiles = null;
		if (snpPath != null ){
			File dir = new File (snpPath);
			snpFiles = dir.list();
		}

		ArrayList <Tuple<String, String>> indelFilePairs = null;
		if (indelPath != null){
			indelFilePairs = new ArrayList <Tuple<String, String>> ();
			if (Utils.fileExists(indelPath + "/deletions") && Utils.fileExists(indelPath + "/insertions") ){
				//insertions and deletions are in separate files.
				for (String inFile:new File(indelPath + "/insertions/").list()){
					String chr = inFile.split("\\.")[0];
					if (!chr.startsWith("chr") || chr.startsWith("chrM")) {
						//the file name prefix for each chromosome file must start with chr
						continue;
					}
					String delFile = "";
					for (String df : new File(indelPath + "/deletions/").list()) {
						String chr2 = df.split("\\.")[0];
						if (chr2.equals(chr)) {
							//this is the matching indel file
							delFile = df;
							break;
						}
					}
					indelFilePairs.add(new Tuple <String, String> (indelPath + "/insertions/"+inFile, 
							indelPath + "/deletions/"+delFile));
				}
			} else {
				for (String indelFile:new File (indelPath).list()){
					//insertions and deletions are in the same file
					String chr = indelFile.split("\\.")[0];
					if (!chr.startsWith("chr") || chr.startsWith("chrM")) {
						//the file name prefix for each chromosome file must start with chr
						continue;
					}
					indelFilePairs.add(new Tuple <String, String> (indelPath + "/"+indelFile,""));
				}
			}
		}


		ArrayList <Tuple <String, Tuple <String, String>>> snpIndelPairFiles = 
			new ArrayList  <Tuple <String, Tuple <String, String>>>();

		if (indelPath == null){
			// ESCA-JAVA0285: snpFiles is never null here
			for (String snpFile: snpFiles) {
				String chr = snpFile.split("\\.")[0];
				if (!chr.startsWith("chr") || chr.startsWith("chrM")) {
					//the file name prefix for each chromosome file must start with chr
					continue;
				}
				snpIndelPairFiles.add(new Tuple <String, Tuple <String, String>> (snpPath+"/"+snpFile, 
								new Tuple <String, String> ("", "")));
			}			
		} else if (snpPath == null){
			// ESCA-JAVA0285: snpFiles is never null here
			for (Tuple <String, String> indelFile: indelFilePairs) {
				snpIndelPairFiles.add(new Tuple <String, Tuple <String, String>> ("", 
						new Tuple <String, String> (indelFile.get_first(), indelFile.get_second())));
			}			
			
		} else {
			// ESCA-JAVA0285: snpFiles is never null here
			for (String snpFile: snpFiles) {
				String chr = snpFile.split("\\.")[0];
				if (!chr.startsWith("chr") || chr.startsWith("chrM")) {
					//the file name prefix for each chromosome file must start with chr
					continue;
				}
				Tuple <String, String> indelFile = new Tuple <String, String> ("", "");
				for (Tuple <String, String> f:indelFilePairs) {
					String name = f.get_first().substring(f.get_first().lastIndexOf('/')+1, f.get_first().length());
					String chr2 = name.split("\\.")[0];
					if (chr2.equals(chr)) {
						//this is the matching indel file
						indelFile = f;
						break;
					}
				}
				snpIndelPairFiles.add(new Tuple <String, Tuple <String, String>> (snpPath+"/"+snpFile, indelFile));
			}			
		}

		return snpIndelPairFiles;
	}
	
	private static void annotate(){
		ArrayList <Tuple <String, Tuple <String, String>>> snpIndelPairFiles = getIndelSNPfileMap();
		//loading variations one chromosome at a time;
		for (Tuple <String, Tuple <String, String>> filePair: snpIndelPairFiles) {
			String chr = "";
			if (filePair.get_first().length() != 0){
				String name = filePair.get_first().substring(filePair.get_first().lastIndexOf('/')+1, 
						filePair.get_first().length());
				chr = name.split("\\.")[0];
			} else {
				String name = filePair.get_second().get_first().substring(
						filePair.get_second().get_first().lastIndexOf('/')+1, 
						filePair.get_second().get_first().length());
				chr = name.split("\\.")[0];
			}
			if (!chr.startsWith("chr")) {
				//the file name prefix for each chromosome file must start with chr
				continue;
			}
			
			ArrayList <VariationRecord> variations = loadVariations(filePair.get_first(), filePair.get_second().get_first(), 
					filePair.get_second().get_second(), format);


			if (variations == null || variations.size() == 0) {
				LB.debug("no variation found");
				continue;
			}

			ArrayList <VariationAnnotationRecord> variationAnnotations = annotateVariationsBatch(variations, annotationExtension );
			if (variationAnnotations.size() == 0) {
				LB.debug("no annotation for any variation found");
				continue;
			}
			writeVariations(variationAnnotations, outputPath + "/" + chr +".annotated.variations.txt"); 
		}
	}

	private static void annotateSingleFile(){
		ArrayList <VariationRecord> variations = loadVariations(snpPath, null,	null, format);
		if (variations == null || variations.size() == 0) {
			LB.debug("no variation found");
			return;
		}

		ArrayList <VariationAnnotationRecord> variationAnnotations = annotateVariationsBatch(variations, annotationExtension );
		if (variationAnnotations.size() == 0) {
			LB.debug("no annotation for any variation found");
			return;
		}
		writeVariations(variationAnnotations, outputPath); 
	}


	public static void main(String [] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);

		LB.Version("Annotate Variations", "$Revision: 1.0 $");
		HashMap<String, String> Variables = null;
		try {
			Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		parse_input(Variables);		//interprets command line args.
		assert(Variables != null);

		if (Utils.isDirectory(snpPath)){
			Utils.creatDirectory(outputPath);
			annotate();
		} else {
			annotateSingleFile();
		}
		LB.close();
	}

}
