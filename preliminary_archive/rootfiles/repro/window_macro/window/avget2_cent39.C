#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent39()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:35 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-1272.818,225.6143,7219.301);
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
   
   Double_t g_avg_et2_cent39_fx1160[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent39_fy1160[8] = { 27.72749, 119.7139, 772.0105, 2080.142, 3983.601, 6176.996, 8206.797, 4429.272 };
   Double_t g_avg_et2_cent39_fex1160[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent39_fey1160[8] = { 0.03959667, 0.2137411, 1.838358, 6.849631, 16.59396, 30.45227, 45.57294, 26.52283 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent39_fx1160,g_avg_et2_cent39_fy1160,g_avg_et2_cent39_fex1160,g_avg_et2_cent39_fey1160);
   gre->SetName("g_avg_et2_cent39");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent391160 = new TH1F("Graph_g_avg_et2_cent391160","Graph",100,0,185.8);
   Graph_g_avg_et2_cent391160->SetMinimum(1);
   Graph_g_avg_et2_cent391160->SetMaximum(6794.695);
   Graph_g_avg_et2_cent391160->SetDirectory(nullptr);
   Graph_g_avg_et2_cent391160->SetStats(0);
   Graph_g_avg_et2_cent391160->SetLineWidth(2);
   Graph_g_avg_et2_cent391160->SetMarkerStyle(20);
   Graph_g_avg_et2_cent391160->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent391160->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent391160->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent391160->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent391160->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent391160->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent391160->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent391160->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent391160->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent391160->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent391160->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent391160->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent391160->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent391160->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent391160->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent391160->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent391160->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent391160->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent391160->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent391160->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent391160);
   
   gre->Draw("apl");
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
