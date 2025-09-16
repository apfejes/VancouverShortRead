package src.lib.ioInterfaces;

import java.io.BufferedReader;
import java.io.FileInputStream;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.util.zip.GZIPInputStream;

/**
 * A generic method for reading in text files
 * @author afejes
 * @version $Revision: 3328 $
 */
public class FileIn {
	
	private static Log_Buffer LB;
	private BufferedReader br = null;
	private String splitstr;
	private final String file;
	private boolean trim;
	
	
	public FileIn(Log_Buffer logbuffer, String file, String split, boolean trim) {		
		LB = logbuffer;
		splitstr = split;
		this.trim = trim;
		this.file = file;
		try {
			if (file.endsWith(".gz")) {
				br = new BufferedReader(new InputStreamReader(
						new GZIPInputStream(new FileInputStream(file))));
			} else {
				br = new BufferedReader(new FileReader(file));
/*
 * 	This is an alternate method that has not been tested, but may provide a significant improvement for large files.
 *  - APF. 2011/04/11.  
 *  http://stackoverflow.com/questions/3049641/filereader-vs-fileinputreader-split-vs-pattern
 * 
 * 				br = new BufferedReader(new InputStreamReader(
					    new FileInputStream(name), encoding));
*/
			}
		} catch (FileNotFoundException fnf) {
			LB.error("Could not find file: " + file);
			LB.die();
		} catch (IOException ioe) {
			LB.error(ioe.getMessage());
			LB.die();
		}
		
		
		
		
		assert (br != null);
	}
	
	public String[] get_next() {
		String line = "";
		try {													//find Connection section in file		
			if ((line = br.readLine()) != null) {
				if (trim) {
					line = line.trim();
				}
				String[] gg = null;
				if (splitstr.compareTo("") != 0) { 
					gg = line.split(splitstr);
					for (int x = 0; x < gg.length; x++) {
						gg[x] = gg[x].trim();
					}
				} else {
					gg = new String[1];
					gg[0] = line;
				}
				return gg;
			} else {
				return null;
			}
		} catch (IOException io) {
			LB.error("Error while reading constants. line = " + line);
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		}	
		return null;
	}
	
	public void close() {
		try {													//open file
			br.close();
		} catch (IOException ioe) {
			LB.error("Could not close file: " + file);
			LB.die();
		}
	}
	
}
