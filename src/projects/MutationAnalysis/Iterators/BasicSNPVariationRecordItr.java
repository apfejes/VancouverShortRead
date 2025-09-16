package src.projects.MutationAnalysis.Iterators;

import java.util.ArrayList;
import java.util.Iterator;

import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.objects.SNP_TYPE;
import src.projects.VariationDatabase.objects.VariationRecord;

public class BasicSNPVariationRecordItr implements VariationItrInterface, Iterator<VariationRecord> {

	private static Log_Buffer LB;
	private ArrayList <VariationRecord> buffer;
	private FileIn fileHandler;
	private long lineNumber;
	private String header;
	private String inputFile;
	public BasicSNPVariationRecordItr(Log_Buffer LB, String file){
		BasicSNPVariationRecordItr.LB = LB;
		buffer = new ArrayList <VariationRecord> ();
		fileHandler = new FileIn (LB, file, "\t", true);
		lineNumber = 0;
		inputFile = file;
		
	}

	@Override
	public boolean hasNext() {
		if (buffer.size() > 0){
			return true;
		}
		
		VariationRecord vr = next();
		if (vr == null){
			return false;
		}
		
		buffer.add(vr);
		return true;
	}

	@Override
	public VariationRecord next() {
		if (buffer.size() > 0){
			VariationRecord vr = buffer.get(0);
			buffer.remove(0);
			return vr;
		}
		
		//read the next variation;
		String line [];
		while ((line = fileHandler.get_next())!=null){
			lineNumber ++;
			if (line[0].startsWith("#")){
				header = Utils.stringArrayToString(line, "\t");
				continue;
			}
			/**
			 * basic format
			 * #chr    position        alt     canonical       mutated_libs    mutated_libs_num
			 * 1       195657139       G       A       A01414  1
			 */
			
			if (line.length != 6){
				LB.error("error in basic format, expecting 6 fields seeing " + line.length + " in line " + lineNumber );
				LB.die();
			}
			return new VariationRecord('S', line[0], -1, Integer.valueOf(line[1]), 
					Integer.valueOf(line[1]), line[2], line[3], line[4], SNP_TYPE.UNKNOWN, -1, -1, "");
		}
		fileHandler.close();
		return null;
	}

	public void close(){
		fileHandler.close();
	}

	@Override
	public String getHeader() {
		// TODO Auto-generated method stub
		return header;
	}

	@Override
	public Iterator<VariationRecord> iterator() {
		// TODO Auto-generated method stub
		return new BasicSNPVariationRecordItr(LB, inputFile);
	}

	@Override
	public void remove() {
		// TODO Auto-generated method stub
		
	}

}
