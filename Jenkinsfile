// This Jenkinsfile is used by Jenkins to run the 'GAF Generation' step of Reactome's release: the
// release's gene_association.reactome file. It requires that the 'Orthoinference'
// step has been run successfully before it can be run.

import org.reactome.release.jenkins.utilities.Utilities

// Shared library maintained at 'release-jenkins-utils' repository.
def utils = new Utilities()
pipeline{
	agent any

	environment {
		OUTPUT_FOLDER = "gaf-graph"
		ARCHIVE = "gene_association.reactome.gz"
		ECR_URL = 'public.ecr.aws/reactome/gaf-graph'
		CONT_NAME = 'gaf_generation_container'
	}

	stages{
		// This stage checks that an upstream project, Orthoinference, was run successfully for its last build.
 		stage('Check if Orthoinference build succeeded'){
 			steps{
 				script{
 					utils.checkUpstreamBuildsSucceeded("Relational-Database-Updates/job/Orthoinference")
 				}
 			}
 		}

		stage('Setup: Pull and clean docker environment'){
			steps{
				sh "docker pull ${ECR_URL}:latest"
				sh """
					if docker ps -a --format '{{.Names}}' | grep -Eq '^${CONT_NAME}\$'; then
						docker rm -f ${CONT_NAME}
					fi
				"""
			}
		}

		stage('Main: Run GAF Generation'){
			steps{
				script{
					def releaseVersion = utils.getReleaseVersion()

					sh "mkdir -p ${env.OUTPUT_FOLDER}"
					sh "rm -rf ${env.OUTPUT_FOLDER}/*"
					withCredentials([ usernamePassword(credentialsId: 'neo4jUsernamePassword', passwordVariable: 'neo4jPass', usernameVariable: 'neo4jUser') ])
					{
						// set +e: the shell runs with -e, which would leave before the log is shown,
						// on the failure the log is for.
						sh """\
							set +e
							docker run \\
							-v \$(pwd)/${env.OUTPUT_FOLDER}:/out \\
							-e NEO4J_URI=bolt://localhost:7687 \\
							-e SPRING_NEO4J_AUTHENTICATION_USERNAME=\$neo4jUser \\
							-e SPRING_NEO4J_AUTHENTICATION_PASSWORD=\$neo4jPass \\
							-u \$(id -u):\$(id -g) \\
							--net=host \\
							--name ${CONT_NAME} \\
							${ECR_URL}:latest \\
							/bin/bash -c 'cd /out && java -jar "\$OLDPWD/target/gaf-graph-jar-with-dependencies.jar" ${releaseVersion}' > gaf-graph.log 2>&1; \\
							status=\$?; cat gaf-graph.log; exit \$status
						"""
					}
				}
			}
		}

		stage('Post: Move the GAF file to the downloads folder'){
			steps{
				script{
					def releaseVersion = utils.getReleaseVersion()
					sh "mkdir -p ${env.ABS_DOWNLOAD_PATH}/${releaseVersion}"
					sh "cp ${env.OUTPUT_FOLDER}/${env.ARCHIVE} ${env.ABS_DOWNLOAD_PATH}/${releaseVersion}/"
					sh "mv ${env.OUTPUT_FOLDER}/${env.ARCHIVE} ."
				}
			}
		}

		// Archive the bulk file and the log on S3.
		stage('Post: Archive Outputs'){
			steps{
				script{
					def dataFiles = ["${env.ARCHIVE}"]
					def logFiles = ["gaf-graph.log"]
					def foldersToDelete = ["${env.OUTPUT_FOLDER}"]
					utils.cleanUpAndArchiveBuildFiles("gaf_graph", dataFiles, logFiles, foldersToDelete)
				}
			}
		}
	}
}