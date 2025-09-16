package src.GUI;

import java.awt.Container;
import java.awt.Dimension;
import java.awt.Graphics;
import java.awt.Toolkit;

import javax.swing.*;


/**
 * Part of the skeleton used for making a GUI
 * @author afejes
 * @version $Revision$
 */
public class SimpleFrameTest {

	
	private SimpleFrameTest() {}
	
	/**
	 * @param args
	 */
	public static void main(String[] args) {
		SimpleFrameTest sft = new SimpleFrameTest();
		SimpleFrame frame = sft.new SimpleFrame();
		frame.setDefaultCloseOperation(JFrame.EXIT_ON_CLOSE);
		frame.setTitle("FindPeaks 4.0 Interface");
		
		frame.setVisible(true);
	}
	
	/** 
	 * Initialize the SimpleFrame, which builds on a JFrame.
	 * @author afejes
	 *
	 */
	public class SimpleFrame extends JFrame {
			
		private static final long serialVersionUID = 1679565201435396934L;
		/** Default width for a window - may want to change this at a later date. */
		public static final int DEFAULT_WIDTH = 800;
		/** Default height for a window - may want to change this at a later date. */
		public static final int DEFAULT_HEIGHT = 600;
		
		public SimpleFrame() {
			Toolkit kit = Toolkit.getDefaultToolkit();
			Dimension screenSize = kit.getScreenSize();
			int loc_h = (screenSize.height - DEFAULT_HEIGHT) /2;
			int loc_w = (screenSize.width - DEFAULT_WIDTH) /2;
			this.setLocation(loc_w, loc_h);
			this.setSize(DEFAULT_WIDTH, DEFAULT_HEIGHT);
			SimplePanel panel = new SimplePanel();
			Container c = this.getContentPane();
			c.add(panel);
		}
	}
	
	// ESCA-JAVA0043:  
	/**
	 * Very Basic Panel for, which builds on a JPanel
	 * @author afejes
	 */
	public class SimplePanel extends JPanel {

		private static final long serialVersionUID = 3189436442052917294L;
		
		public void paintComponent(Graphics g) {
			super.paintComponent(g);
			g.drawString("A simple message", 75, 100);
		}
		
		
	}
	
	

}
