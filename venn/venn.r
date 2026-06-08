library(VennDiagram)

# read the data
data <- read.delim("/home/wanghj/project_scr/venn/demo.txt", header = TRUE)

# convert the data to vectors and ensure the elements are unique
vec1 <- na.omit(unique(as.vector(data$PH3.500ppm.up)))
vec2 <- na.omit(unique(as.vector(data$PH3.500ppm.down)))
vec3 <- na.omit(unique(as.vector(data$H.1h40min.up)))
vec4 <- na.omit(unique(as.vector(data$H.1h40min.down)))
vec5 <- na.omit(unique(as.vector(data$P.H.1h40min.up)))
vec6 <- na.omit(unique(as.vector(data$P.H.1h40min.down)))


# create a list of vectors
list_data <- list("PH3-500ppm up" = vec1, "PH3-500ppm down" = vec2, "H-1h40min up" = vec3, "H-1h40min down" = vec4, "P+H-1h40min up" = vec5, "P+H-1h40min down" = vec6)

venn6 <- function(data_list, file_name, main = "") {
    pdf(paste(file_name, ".pdf", sep = ""), h = 10, w = 10)
    venn.plot <- venn.diagram(
        x = data_list,
        filename = NULL,
        fill = c("red", "green", "blue", "yellow", "purple", "pink"),
        alpha = 0.50,
        cat.col = c("red", "green", "blue", "yellow", "purple", "pink"),
        cat.cex = 1.5,
        cat.fontface = "bold",
        margin = 0.05
    )
    grid.draw(venn.plot)
    dev.off()

    png(paste(file_name, ".png", sep = ""), h = 3000, w = 3000, res = 300)
    venn.plot <- venn.diagram(
        x = data_list,
        filename = NULL,
        fill = c("red", "green", "blue", "yellow", "purple", "pink"),
        alpha = 0.50,
        cat.col = c("red", "green", "blue", "yellow", "purple", "pink"),
        cat.cex = 1.5,
        cat.fontface = "bold",
        margin = 0.05
    )
    grid.draw(venn.plot)
    dev.off()
}

# Call the venn6 function
venn6(list_data, file_name = "/home/wanghj/project_scr/venn/demo")
