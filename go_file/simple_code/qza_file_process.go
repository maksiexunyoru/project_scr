package main

import (
	"bufio"
	"encoding/csv"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"strings"
)

func main() {
	if len(os.Args) < 2 {
		fmt.Println("Usage: go run main.go <directory>")
		os.Exit(1)
	}

	directory := os.Args[1]
	csvFilename := filepath.Join(directory, "MANIFEST")

	// Process CSV file and get name changes
	nameChanges, err := processCSV(csvFilename)
	if err != nil {
		fmt.Println(err)
		os.Exit(1)
	}
	fmt.Print(nameChanges, "\n")
	// Rename files based on name changes
	renameFiles(directory, nameChanges)
}

// Process CSV file and return a map of old names to new names
func processCSV(filename string) (map[string]string, error) {
	file, err := os.Open(filename)
	if err != nil {
		return nil, fmt.Errorf("Error opening CSV file: %s", err)
	}
	defer file.Close()

	tempFilename := filename + ".tmp"
	tempFile, err := os.Create(tempFilename)
	if err != nil {
		return nil, fmt.Errorf("Error creating temp file: %s", err)
	}
	defer tempFile.Close()

	nameChanges := make(map[string]string)
	scanner := bufio.NewScanner(file)
	for scanner.Scan() {
		line := scanner.Text()

		if strings.HasPrefix(line, "#") {
			fmt.Fprintln(tempFile, line)
			continue
		}

		r := csv.NewReader(strings.NewReader(line))
		record, err := r.Read()
		if err != nil {
			if err == io.EOF {
				break
			}
			fmt.Printf("Error reading record: %s\n", err)
			continue
		}

		if len(record) >= 2 {
			originalSampleName := record[0]
			updatedSampleName := strings.ReplaceAll(record[0], "_", "-")
			record[0] = updatedSampleName
			nameChanges[originalSampleName] = updatedSampleName

			for oldName, newName := range nameChanges {
				if strings.Contains(record[1], oldName) {
					record[1] = strings.Replace(record[1], oldName, newName, -1)
				}
			}
		}

		fmt.Fprintln(tempFile, strings.Join(record, ","))
	}

	if err := scanner.Err(); err != nil {
		return nil, fmt.Errorf("Error reading file: %s", err)
	}

	tempFile.Close()
	file.Close()

	os.Remove(filename)
	os.Rename(tempFilename, filename)

	return nameChanges, nil
}

func renameFiles(directory string, nameChanges map[string]string) error {
	files, err := os.ReadDir(directory)
	if err != nil {
		return fmt.Errorf("Error reading directory: %s", err)
	}

	for _, file := range files {
		fileName := file.Name()
		if strings.HasSuffix(fileName, ".fastq.gz") {
			// fmt.Println("Processing file:", fileName)
			originalFilename := fileName
			newFilename := originalFilename
			for oldName, newName := range nameChanges {
				if strings.Contains(newFilename, oldName) {
					newFilename = strings.Replace(newFilename, oldName, newName, -1)
					// fmt.Println("New filename after replace:", newFilename)
				}
			}
			if newFilename != originalFilename {
				oldPath := filepath.Join(directory, originalFilename)
				newPath := filepath.Join(directory, newFilename)
				if err := os.Rename(oldPath, newPath); err != nil {
					return fmt.Errorf("Error renaming file from %s to %s: %s", oldPath, newPath, err)
				}
			}
		} else {
			fmt.Println("Skipping non-.fastq.gz file:", fileName)
		}
	}
	return nil
}
