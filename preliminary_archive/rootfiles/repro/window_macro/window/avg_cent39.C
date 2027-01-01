#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent39()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-0.637831,227.8704,3.614375);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et_cent39_fx1080[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent39_fy1080[8] = { 0.01580551, 0.0623701, 0.1858031, 0.4618916, 0.8586399, 1.379823, 2.030568, 2.616742 };
   Double_t g_avg_et_cent39_fex1080[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent39_fey1080[8] = { 5.881845e-05, 0.0002346182, 0.0007083387, 0.001791062, 0.003376479, 0.005495834, 0.008129539, 0.01052088 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent39_fx1080,g_avg_et_cent39_fy1080,g_avg_et_cent39_fex1080,g_avg_et_cent39_fey1080);
   gre->SetName("g_avg_et_cent39");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent391080 = new TH1F("Graph_g_avg_et_cent391080","Graph",100,0,185.8);
   Graph_g_avg_et_cent391080->SetMinimum(0);
   Graph_g_avg_et_cent391080->SetMaximum(3.401765);
   Graph_g_avg_et_cent391080->SetDirectory(nullptr);
   Graph_g_avg_et_cent391080->SetStats(0);
   Graph_g_avg_et_cent391080->SetLineWidth(2);
   Graph_g_avg_et_cent391080->SetMarkerStyle(20);
   Graph_g_avg_et_cent391080->SetMarkerSize(1.2);
   Graph_g_avg_et_cent391080->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent391080->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent391080->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent391080->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent391080->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent391080->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent391080->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent391080->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent391080->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent391080->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent391080->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent391080->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent391080->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent391080->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent391080->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent391080->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent391080->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent391080->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent391080->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent391080->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent391080);
   
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"78-80%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
