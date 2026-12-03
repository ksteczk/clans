package clans.gui;

import java.awt.Component;
import java.awt.Dialog;
import java.awt.FileDialog;
import java.awt.Frame;
import java.awt.Window;
import java.io.File;
import java.util.Locale;

import javax.swing.JFileChooser;
import javax.swing.SwingUtilities;

/**
 * Provides native OS file open/save dialogs via {@link java.awt.FileDialog} while keeping the
 * shared last-used directory synchronized across CLANS windows (including {@link ProgramWindow#fc}).
 */
public final class NativeFileDialogs {

    private static volatile File lastDirectory = resolveInitialDirectory();

    private NativeFileDialogs() {
    }

    private static File resolveInitialDirectory() {
        File dir = new File(System.getProperty("user.dir", "."));
        return dir.isDirectory() ? dir : new File(".");
    }

    public static File getLastDirectory() {
        File dir = lastDirectory;
        if (dir == null || !dir.isDirectory()) {
            dir = resolveInitialDirectory();
            lastDirectory = dir;
        }
        return dir;
    }

    public static void setLastDirectory(File dir) {
        if (dir == null) {
            return;
        }
        File resolved = dir.isDirectory() ? dir : dir.getParentFile();
        if (resolved != null && resolved.isDirectory()) {
            lastDirectory = resolved;
            try {
                if (ProgramWindow.fc != null) {
                    ProgramWindow.fc.setCurrentDirectory(resolved);
                }
            } catch (Throwable ignored) {
            }
        }
    }

    public static File chooseOpenFile(Component parent, String title) {
        FileDialog dialog = createFileDialog(parent, title, FileDialog.LOAD);
        dialog.setMultipleMode(false);
        dialog.setDirectory(getLastDirectory().getAbsolutePath());
        dialog.setVisible(true);

        String file = dialog.getFile();
        if (file == null) {
            return null;
        }
        File chosen = new File(dialog.getDirectory(), file);
        setLastDirectory(chosen.getParentFile());
        return chosen;
    }

    public static File[] chooseOpenFiles(Component parent, String title) {
        FileDialog dialog = createFileDialog(parent, title, FileDialog.LOAD);
        dialog.setMultipleMode(true);
        dialog.setDirectory(getLastDirectory().getAbsolutePath());
        dialog.setVisible(true);

        File[] files = dialog.getFiles();
        if (files == null || files.length == 0) {
            String single = dialog.getFile();
            if (single == null) {
                return null;
            }
            files = new File[] { new File(dialog.getDirectory(), single) };
        }
        setLastDirectory(files[0].getParentFile());
        return files;
    }

    public static File chooseSaveFile(Component parent, String title, File defaultFile) {
        FileDialog dialog = createFileDialog(parent, title, FileDialog.SAVE);
        File initialDir = getLastDirectory();
        if (defaultFile != null) {
            File defaultParent = defaultFile.isDirectory() ? defaultFile : defaultFile.getParentFile();
            if (defaultParent != null && defaultParent.isDirectory()) {
                initialDir = defaultParent;
            }
            if (!defaultFile.isDirectory() && defaultFile.getName() != null && !defaultFile.getName().isEmpty()) {
                dialog.setFile(defaultFile.getName());
            }
        }
        dialog.setDirectory(initialDir.getAbsolutePath());
        dialog.setVisible(true);

        String file = dialog.getFile();
        if (file == null) {
            return null;
        }
        File chosen = new File(dialog.getDirectory(), file);
        setLastDirectory(chosen.getParentFile());
        return chosen;
    }

    public static File chooseDirectory(Component parent, String title) {
        String os = System.getProperty("os.name", "").toLowerCase(Locale.ROOT);
        if (os.contains("mac")) {
            String previousProp = System.getProperty("apple.awt.fileDialogForDirectories");
            System.setProperty("apple.awt.fileDialogForDirectories", "true");
            try {
                FileDialog dialog = createFileDialog(parent, title, FileDialog.LOAD);
                dialog.setDirectory(getLastDirectory().getAbsolutePath());
                dialog.setVisible(true);
                String file = dialog.getFile();
                if (file == null) {
                    return null;
                }
                File chosen = new File(dialog.getDirectory(), file);
                setLastDirectory(chosen);
                return chosen;
            } finally {
                if (previousProp == null) {
                    System.clearProperty("apple.awt.fileDialogForDirectories");
                } else {
                    System.setProperty("apple.awt.fileDialogForDirectories", previousProp);
                }
            }
        }

        JFileChooser chooser = new JFileChooser(getLastDirectory());
        chooser.setDialogTitle(title);
        chooser.setFileSelectionMode(JFileChooser.DIRECTORIES_ONLY);
        chooser.setAcceptAllFileFilterUsed(false);
        if (chooser.showOpenDialog(parent) == JFileChooser.APPROVE_OPTION) {
            File chosen = chooser.getSelectedFile();
            setLastDirectory(chosen);
            return chosen;
        }
        return null;
    }

    private static FileDialog createFileDialog(Component parent, String title, int mode) {
        Window owner = null;
        if (parent instanceof Window) {
            owner = (Window) parent;
        } else if (parent != null) {
            owner = SwingUtilities.getWindowAncestor(parent);
        }
        String resolvedTitle = (title != null && !title.trim().isEmpty())
                ? title
                : (mode == FileDialog.SAVE ? "Save File" : "Open File");
        if (owner instanceof Dialog) {
            return new FileDialog((Dialog) owner, resolvedTitle, mode);
        }
        if (owner instanceof Frame) {
            return new FileDialog((Frame) owner, resolvedTitle, mode);
        }
        return new FileDialog((Frame) null, resolvedTitle, mode);
    }
}
